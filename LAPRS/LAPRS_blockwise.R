# LAPRS: blockwise genome-wide implementation
#
# Fits LAPRS genome-wide using LD blocks and an exact global residual for scalable estimation 
# of a full genome-wide p x p LD matrix.
#
# Main inputs:
#   G             : n x p genotype matrix
#   y             : phenotype vector of length n
#   variant_map   : variant annotation containing x_col, chr, and pos
#   block_indices : genomic/LD block definitions
#   gene_chr      : chromosome of the protein-coding gene
#   gene_pos      : genomic position of the protein-coding gene
#   prep          : optional precomputed output from prepare_laprs_blocks()
#   alpha_cis, kappa : parameters controlling the distance-informed cis prior
#   max_iter, tol, sigma_tol : convergence controls
#   tau_init, sigma2_init, rho_prior_expected, rho_prior_weight :
#                              initial values / global sparsity hyperparameters
#   a_lambda, b_lambda, tau_shape, tau_rate :
#                              local precision and slab-variance hyperparameters
#   obs_idx       : indices of individuals with observed phenotype
#   geno_chunk_size : number of genotype columns processed per chunk
#   verbose       : print fitting diagnostics
#
# Returns genome-wide posterior effects, PIPs, cis/trans assignments,
# hyperparameters, convergence diagnostics, standardization parameters,
# raw-scale coefficients, and training prediction summaries.

laprs_blockwise <- function(G, y, variant_map, block_indices, gene_chr, gene_pos, 
                            prep = NULL, alpha_cis = 1.5, kappa = 1.5e5, max_iter = 50, tol = 1e-5,
                            tau_init = c(0.3, 0.05), sigma2_init = 1, rho_prior_expected = 100,
                            rho_prior_weight = 1, a_lambda = 2, b_lambda = 2, tau_shape = 2, tau_rate = 1e-2,
                            obs_idx = which(!is.na(y)), geno_chunk_size = 100L, sigma_tol = 1e-3, verbose = TRUE
                            ){
  
  eps <- 1e-8
  K <- 2L

  if(is.data.frame(y)){
    if(ncol(y) != 1L)
      stop("y must contain exactly one protein phenotype.")
    y <- as.numeric(y[[1L]])
    
  }else if(is.matrix(y)){
    if(ncol(y) != 1L)
      stop("y must contain exactly one protein phenotype.")
    y <- as.numeric(y[, 1L])
    
  }else{
    y <- as.numeric(y)
  }
  
  if(length(y) != nrow(G)){
    stop("length(y) = ", length(y), " but nrow(G) = ", nrow(G), ". G and y must refer to the same individuals.")
  }

  obs_idx <- as.integer(obs_idx)
  if(anyNA(obs_idx) || any(obs_idx < 1L) || any(obs_idx > nrow(G))){
    stop("obs_idx contains invalid row indices.")
  }
  if(anyNA(y[obs_idx])){
    stop("obs_idx contains individuals with missing y.")
  }
  
  # Prepare or reuse static block statistics
  if(is.null(prep)){
    prep <- prepare_laprs_blocks(
      G = G,
      y = y,
      obs_idx = obs_idx,
      variant_map = variant_map,
      block_indices = block_indices,
      gene_chr = gene_chr,
      gene_pos = gene_pos,
      alpha_cis = alpha_cis,
      kappa = kappa
    )
  }else{
    # Cached prep determines the exact individuals used to calculate R, b, x_mean, and x_sd
    obs_idx <- as.integer(prep$obs_idx)
    
    if(anyNA(obs_idx) || any(obs_idx < 1L) || any(obs_idx > nrow(G))){
      stop("Cached prep$obs_idx is incompatible with supplied G.")
    }
    if(anyNA(y[obs_idx])){
      stop("Cached prep$obs_idx contains missing y values.")
    }
    if(verbose){
      cat("Using prepared blocks:", length(prep$blocks), "blocks |",
          sum(vapply(prep$blocks, function(z) length(z$x_col), integer(1))), "variants\n"
      )
    }
  }
  if(verbose){
    cat("Finished block preparation:", length(prep$blocks), "blocks |",
        sum(vapply(prep$blocks, function(z) length(z$x_col), integer(1))), "variants\n"
    )
  }
  
  # Prep check
  static_ok <- vapply(prep$blocks, function(z){
    pb <- length(z$x_col)
    pb > 0L &&
        length(z$x_mean) == pb &&
        length(z$x_sd) == pb &&
        nrow(z$R) == pb &&
        ncol(z$R) == pb &&
        length(z$b) == pb
    },
    logical(1)
  )
  
  if(!all(static_ok)){
    bad <- which(!static_ok)
    stop("Static prep dimension mismatch in block(s): ", paste(head(bad, 10L), collapse = ", "))
  }
  
  max_x_col <- max(vapply(prep$blocks, function(z) max(z$x_col), numeric(1)))
  if(max_x_col > ncol(G)){
    stop("Prepared genotype columns are incompatible with supplied G: ", "max x_col = ", max_x_col, ", ncol(G) = ", ncol(G))
  }
  
  # Check variant map
  required_vm <- c("x_col", "chr", "pos")
  if(!all(required_vm %in% names(variant_map))){
    stop("variant_map must contain columns: ", paste(required_vm, collapse = ", "))
  }
  
  # Phenotype standardization
  y_obs <- as.numeric(y[obs_idx])
  y_mean <- prep$y_mean
  y_sd <- prep$y_sd
  
  if(!is.finite(y_sd) || y_sd <= 0){
    stop("Invalid prep$y_sd.")
  }
  
  y_std <- (y_obs - y_mean) / y_sd
  
  # Initialize global + local VI state
  init <- initialize_laprs_block_state(prep = prep, rho_prior_expected = rho_prior_expected, 
                                       rho_prior_weight = rho_prior_weight, tau_init = tau_init, 
                                       sigma2_init = sigma2_init)
  prep <- init$prep
  p_total <- init$p_total
  a_rho <- init$a_rho
  b_rho <- init$b_rho
  rho <- init$rho
  logit_rho <- init$logit_rho
  tau_k <- init$tau_k
  sigma2 <- init$sigma2
  n <- prep$n

  # Check initialized state
  state_ok <- vapply(prep$blocks, function(z){
      pb <- length(z$x_col)
      length(z$r) == pb && nrow(z$phi) == pb && ncol(z$phi) == K && length(z$lambda) == pb && 
        nrow(z$mu) == pb && ncol(z$mu) == K && nrow(z$v) == pb && ncol(z$v) == K && length(z$beta_hat) == pb && 
        length(z$Ej2) == pb }, logical(1))
  if(!all(state_ok)){
    bad <- which(!state_ok)
    stop("Initialized LAPRS state dimension mismatch in block(s): ", paste(head(bad, 10L), collapse = ", "))
  }

  # Reconstruct block-specific SNP annotation and cis/trans prior
  # We ignore cached snp_chr, snp_pos, pi_mat.
  for(bb in seq_along(prep$blocks)){
    z <- prep$blocks[[bb]]
    pb <- length(z$x_col)
    idx_vm <- match(z$x_col, variant_map$x_col)
    if(anyNA(idx_vm)){
      stop("Could not match all genotype columns to variant_map ", "for block ", bb)
    }

    snp_chr <- as.integer(variant_map$chr[idx_vm])
    snp_pos <- as.numeric(variant_map$pos[idx_vm])
    if(length(snp_chr) != pb || length(snp_pos) != pb){
      stop("Annotation dimension mismatch in block ", bb)
    }

    d <- rep(Inf, pb)
    same_chr <- !is.na(snp_chr) & !is.na(snp_pos) & snp_chr == gene_chr
    d[same_chr] <- abs(snp_pos[same_chr] - gene_pos)
    pi_cis <- plogis(alpha_cis - d / kappa)
    z$pi_mat_local <- cbind(cis = pi_cis, trans = 1 - pi_cis)
    prep$blocks[[bb]] <- z
  }

  # Verify local priors
  prior_ok <- vapply(prep$blocks, function(z){
      pb <- length(z$x_col)
      is.matrix(z$pi_mat_local) && nrow(z$pi_mat_local) == pb && ncol(z$pi_mat_local) == 2L }, logical(1))
  if(!all(prior_ok)){
    bad <- which(!prior_ok)
    stop("Local cis/trans prior dimension mismatch in block(s): ", paste(head(bad, 10L), collapse = ", "))
  }

  # Helper: X_b' vec / n, where X_b is standardized using the training x_mean/x_sd
  block_cprod_std <- function(z, vec){
    pb <- length(z$x_col)
    ans <- numeric(pb)
    sum_vec <- sum(vec)
    starts <- seq.int(1L, pb, by = geno_chunk_size)
    for(ss in starts){
      ee <- min(ss + geno_chunk_size - 1L, pb)
      jj <- ss:ee
      x_col_j <- z$x_col[jj]
      x_mean_j <- z$x_mean[jj]
      x_sd_j <- z$x_sd[jj]
      X_j <- as.matrix(G[ obs_idx, x_col_j, drop = FALSE ])

      # Mean-impute exactly as during preparation
      if(anyNA(X_j)){
        for(cc in seq_len(ncol(X_j))){
          miss <- is.na(X_j[, cc])
          if(any(miss)){
            X_j[miss, cc] <- x_mean_j[cc]
          }
        }
      }
      
      ans[jj] <- (as.numeric(crossprod(X_j, vec)) - x_mean_j * sum_vec) / (x_sd_j * n)
      rm(X_j, x_col_j, x_mean_j, x_sd_j)
    }
    ans
  }

  # Helper: X_b beta
  # where X_b is standardized using training means/SDs.
  block_score_std <- function(z, beta){
    pb <- length(z$x_col)
    if(length(beta) != pb){
      stop("beta length mismatch in block_score_std().")
    }

    score <- numeric(n)
    starts <- seq.int(1L, pb, by = geno_chunk_size)
    for(ss in starts){
      ee <- min(ss + geno_chunk_size - 1L, pb)
      jj <- ss:ee
      x_col_j <- z$x_col[jj]
      x_mean_j <- z$x_mean[jj]
      x_sd_j <- z$x_sd[jj]
      beta_j <- beta[jj]
      X_j <- as.matrix(G[ obs_idx, x_col_j, drop = FALSE ])

      # Mean-impute exactly as during preparation
      if(anyNA(X_j)){
        for(cc in seq_len(ncol(X_j))){
          miss <- is.na(X_j[, cc])
          if(any(miss)){
            X_j[miss, cc] <- x_mean_j[cc]
          }
        }
      }
      beta_scaled <- beta_j / x_sd_j
      score <- score + as.numeric(X_j %*% beta_scaled) - sum(x_mean_j * beta_scaled)
      rm(X_j, beta_scaled, beta_j, x_col_j, x_mean_j, x_sd_j)
    }
    score
  }

  # Initial exact global residual
  # beta starts at zero after initialization: residual = y_std - X beta = y_std
  residual <- y_std
  converged <- FALSE
  sigma_history <- numeric(max_iter)
  rss_history <- numeric(max_iter)
  posterior_var_history <- numeric(max_iter)
  pred_sd_history <- numeric(max_iter)
  training_r2_history <- numeric(max_iter)

  # VI loop
  vi_start <- proc.time()[["elapsed"]]
  for(iter in seq_len(max_iter)){
    iter_start <- proc.time()[["elapsed"]]
    rho_old <- rho
    sigma2_old <- sigma2
    total_beta_change <- 0

    # Block-by-block conditional updates
    for(bb in seq_along(prep$blocks)){
      z <- prep$blocks[[bb]]
      R <- z$R
      pi_mat <- z$pi_mat_local
      r <- z$r
      phi <- z$phi
      lambda <- z$lambda
      mu <- z$mu
      v <- z$v
      beta_hat <- z$beta_hat
      beta_old_block <- beta_hat
      pb <- length(beta_hat)

      Xt_residual <- block_cprod_std(z = z, vec = residual)
      Rbeta_empirical <- as.numeric(R %*% beta_old_block) - eps * beta_old_block
      b_current <- Xt_residual + Rbeta_empirical
      rm(Xt_residual, Rbeta_empirical)

      # Same within-block laprs coordinate update
      u <- as.vector(R %*% beta_hat)
      for(j in seq_len(pb)){
        old_beta <- beta_hat[j]
        b_tilde <- b_current[j] - (u[j] - R[j, j] * old_beta)

        # Slab posterior
        for(k in seq_len(K)){
          prior_var <- tau_k[k] / lambda[j]
          v[j, k] <- 1 / (n * R[j, j] / sigma2 + 1 / prior_var)
          mu[j, k] <- v[j, k] * (n * b_tilde / sigma2)
        }

        # Cis/trans responsibility
        log_phi <- numeric(K)
        for(k in seq_len(K)){
          prior_var <- tau_k[k] / lambda[j]
          log_phi[k] <- log(pi_mat[j, k] + 1e-16) + 0.5 * log(v[j, k] / prior_var) + 0.5 * (mu[j, k]^2 / v[j, k]
            )
        }
        phi[j, ] <- exp(log_phi - max(log_phi))
        phi[j, ] <- phi[j, ] / sum(phi[j, ])
        log_slab <- matrixStats::logSumExp(log_phi)

        # Posterior inclusion probability
        logit_r <- logit_rho + log_slab
        r[j] <- plogis(logit_r)

        # Posterior mean
        beta_hat[j] <- r[j] * sum(phi[j, ] * mu[j, ])
        delta <- beta_hat[j] - old_beta
        if(abs(delta) > 0){
          u <- u + R[, j] * delta
        }
      }

      # Second moments
      Eb2 <- mu^2 + v
      Ej2 <- r * rowSums(phi * Eb2)

      # Local precision
      lambda <- (a_lambda + 1) / (b_lambda + Ej2)
      lambda <- pmin(pmax(lambda, 1e-3), 1e3)

      # Block coefficient change
      delta_block <- beta_hat - beta_old_block
      total_beta_change <- total_beta_change + sum(abs(delta_block))

      if(any(delta_block != 0)){
        residual <- residual - block_score_std(z = z, beta = delta_block)
      }

      # Write state back
      z$r <- r
      z$phi <- phi
      z$lambda <- lambda
      z$mu <- mu
      z$v <- v
      z$beta_hat <- beta_hat
      z$Ej2 <- Ej2
      prep$blocks[[bb]] <- z
      rm(z, R, pi_mat, r, phi, lambda, mu, v, beta_hat, beta_old_block, delta_block, b_current, u, Eb2, Ej2)
    }

    # Global rho update
    sum_r <- sum(vapply(prep$blocks, function(z) sum(z$r), numeric(1)))
    expected_nonnull <- sum_r
    A_rho <- a_rho + sum_r
    B_rho <- b_rho + p_total - sum_r
    logit_rho <- digamma(A_rho) - digamma(B_rho)
    rho <- A_rho / (A_rho + B_rho)

    # Global tau update
    for(k in seq_len(K)){
      total_weight <- 0
      total_weight_Ej2 <- 0
      for(bb in seq_along(prep$blocks)){
        z <- prep$blocks[[bb]]
        weight <- z$r * z$phi[, k]
        total_weight <- total_weight + sum(weight)
        total_weight_Ej2 <- total_weight_Ej2 + sum(weight * z$Ej2)
      }

      shape <- tau_shape + 0.5 * total_weight
      rate <- tau_rate + 0.5 * total_weight_Ej2
      tau_k[k] <- rate / shape
    }

    # Exact global sigma2 update
    # residual: y_std - X beta_hat
    sum_beta_var <- 0
    for(bb in seq_along(prep$blocks)){
      z <- prep$blocks[[bb]]
      beta_var <- pmax(z$Ej2 - z$beta_hat^2, 0)
      sum_beta_var <- sum_beta_var + sum(beta_var)
    }

    rss_per_n <- mean(residual^2)
    sigma2_new <- rss_per_n + sum_beta_var
    if(!is.finite(sigma2_new) || sigma2_new <= 0){
      stop("Exact sigma2 update produced invalid value: ", sigma2_new, " at iteration ", iter)
    }

    # Preserve original sigma damping
    sigma2 <- 0.9 * sigma2 + 0.1 * max(sigma2_new, 1e-6)

    # Histories / cheap diagnostics
    pred_std <- y_std - residual
    sigma_history[iter] <- sigma2
    rss_history[iter] <- rss_per_n
    posterior_var_history[iter] <- sum_beta_var
    pred_sd_history[iter] <- sd(pred_std)
    training_r2_history[iter] <- if(sd(pred_std) > 0){
      cor(pred_std, y_std)^2
    }else{
      0
    }

    # Convergence
    diff_beta <- total_beta_change / p_total
    diff_rho <- abs(rho - rho_old)
    diff_sigma <- abs(sigma2 - sigma2_old)
    iter_time <- proc.time()[["elapsed"]] - iter_start
    if(verbose){
      cat("iter", iter, "| iteration time:", round(iter_time, 1), "sec", "| total VI:", round((
        proc.time()[["elapsed"]] - vi_start) / 60, 1), "min\n")
      cat("iter", iter, "| beta diff", diff_beta, "| rho", rho, "| expected nonnull", round(expected_nonnull),
        "| rho diff", diff_rho, "| tau", paste(round(tau_k, 6), collapse = ", "), "| RSS/n", rss_per_n,
        "| posterior var", sum_beta_var, "| sigma2 raw", sigma2_new, "| sigma2", sigma2, "| pred SD",
        pred_sd_history[iter], "| train R2", training_r2_history[iter], "\n")
    }

    # Same main convergence criterion as before
    if(diff_beta < tol && diff_rho < tol && diff_sigma < sigma_tol){
      converged <- TRUE
      if(verbose){
        cat("VI converged at iteration", iter, "\n")
      }

      break
    }
  }

  # Trim histories
  sigma_history <- sigma_history[ seq_len(iter) ]
  rss_history <- rss_history[ seq_len(iter) ]
  posterior_var_history <- posterior_var_history[ seq_len(iter) ]
  pred_sd_history <- pred_sd_history[ seq_len(iter) ]
  training_r2_history <- training_r2_history[ seq_len(iter) ]

  # Combine block output
  x_col <- unlist(lapply(prep$blocks, `[[`, "x_col"), use.names = FALSE)
    beta_hat <- unlist(lapply(prep$blocks, `[[`, "beta_hat"), use.names = FALSE)
    r <- unlist(lapply(prep$blocks, `[[`, "r"), use.names = FALSE)
    phi <- do.call(rbind, lapply(prep$blocks, `[[`, "phi"))
    lambda <- unlist(lapply(prep$blocks, `[[`, "lambda"), use.names = FALSE)
    mu <- do.call(rbind, lapply(prep$blocks, `[[`, "mu"))
    v <- do.call(rbind, lapply(prep$blocks, `[[`, "v"))
    Ej2 <- unlist(lapply(prep$blocks, `[[`, "Ej2"), use.names = FALSE)
    x_mean <- unlist(lapply(prep$blocks, `[[`, "x_mean"), use.names = FALSE)
    x_sd <- unlist(lapply(prep$blocks, `[[`, "x_sd"), use.names = FALSE)

  # Gamma
    gamma <- cbind(spike = 1 - r, cis = r * phi[, 1], trans = r * phi[, 2])

  # Auxiliary outputs
    active <- r > 0.1
    if(any(active)){
      S <- sum(Ej2[active])
      M <- sum(beta_hat[active]^2)
      xi <- if(is.finite(M) && M > 0){ sqrt(S / M) }else{ NA_real_ }
  }else{
      xi <- NA_real_ }
    beta_xi <- if(is.finite(xi)){ xi * beta_hat }else{ rep(NA_real_, length(beta_hat)) }
    beta_conditional <- rowSums(phi * mu)

  # Raw-scale coefficients
    beta_raw <- y_sd * beta_hat / x_sd
    intercept <- y_mean - sum(x_mean * beta_raw)

  # Final exact training prediction
    pred_std <- y_std - residual
    final_training_r2 <- if(sd(pred_std) > 0){ cor(pred_std, y_std)^2 }else{ 0 }
    final_rss_per_n <- mean(residual^2)
    final_pred_sd <- sd(pred_std)

  # Return
    list(beta = beta_hat,
    beta_raw = beta_raw, intercept = intercept,
    blocks = lapply(prep$blocks, function(z){ list(x_col = z$x_col, x_mean = z$x_mean, x_sd = z$x_sd) }),
    beta_xi = beta_xi, beta_conditional = beta_conditional,
    gamma = gamma, r = r, phi = phi,
    rho = rho, rho_A = A_rho, rho_B = B_rho,
    xi = xi,
    lambda = lambda, tau = tau_k, mu = mu, v = v,
    sigma2 = sigma2,
    sigma_history = sigma_history,
    rss_history = rss_history,
    posterior_var_history = posterior_var_history,
    pred_sd_history = pred_sd_history,
    training_r2_history = training_r2_history,
    training_r2 = final_training_r2,
    final_rss_per_n = final_rss_per_n,
    final_pred_sd = final_pred_sd,
    x_col = x_col, x_mean = x_mean, x_sd = x_sd,
    y_mean = y_mean, y_sd = y_sd,
    n = n, p = p_total,
    iterations = iter, converged = converged,
    diff_beta = diff_beta, diff_rho = diff_rho, diff_sigma = diff_sigma,
    alpha_cis = alpha_cis, kappa = kappa,
    rho_prior_expected = rho_prior_expected,
    rho_prior_weight = rho_prior_weight) }
