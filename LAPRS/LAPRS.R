# LAPRS: full-matrix implementation
#
# Fits the LAPRS hierarchical Bayesian model using a single genotype matrix and
# full LD matrix R = X'X / n. For simulations or moderate-dimensional
# analyses with a given full p x p LD matrix.
#
# Main inputs:
#   X        : n x p genotype matrix
#   y        : phenotype vector of length n
#   snp_chr  : chromosome for each variant
#   snp_pos  : genomic position for each variant
#   gene_chr : chromosome of the protein-coding gene
#   gene_pos : genomic position of the protein-coding gene
#   alpha_cis, kappa : parameters controlling the distance-informed cis prior
#   max_iter, tol    : VI convergence controls
#   tau_init, sigma2_init, rho_prior_expected, rho_prior_strength :
#                      initial values / hyperparameters for global shrinkage
#   a_lambda, b_lambda, tau_shape, tau_rate :
#                      hyperparameters for local precision and slab variances
#
# Returns posterior effect estimates, PIPs, cis/trans assignment probabilities,
# hyperparameter estimates, and fitted LD/summary-statistic quantities.

laprs <- function(
    X, y, snp_chr, snp_pos, gene_chr, gene_pos,
    alpha_cis = 1.5, kappa = 1.5e5,
    max_iter = 200, tol = 1e-5,
    tau_init = c(0.3, 0.05), sigma2_init = 1,
    rho_prior_expected = 100, rho_prior_strength = 20,
    a_lambda = 2, b_lambda = 2,
    tau_shape = 2, tau_rate = 1e-2
){
  
  X <- Matrix::Matrix(X, sparse = TRUE)
  X <- scale(X)
  y <- as.vector(scale(y))
  
  xi <- 1
  eps <- 1e-8
  n <- nrow(X)
  p <- ncol(X)
  
  m_rho <- min(rho_prior_expected, p - 1)
  a_rho <- rho_prior_strength
  b_rho <- rho_prior_strength * (p / m_rho - 1)
  
  rho_init <- a_rho / (a_rho + b_rho)
  A_rho <- a_rho
  B_rho <- b_rho
  rho <- rho_init
  logit_rho <- log(rho_init) - log1p(-rho_init)
  r <- rep(rho_init, p)
  
  R <- crossprod(X) / n + diag(1e-08, nrow = p)
  b <- as.vector(crossprod(X, y) / n)
  
  # Fixed cis/trans prior
  d <- rep(Inf, length(snp_pos))
  same_chr <- snp_chr == gene_chr
  d[same_chr] <- abs(snp_pos[same_chr] - gene_pos)
  
  pi_cis <- plogis(alpha_cis - d / kappa)
  pi_trans <- 1 - pi_cis
  pi_mat <- cbind(pi_cis, pi_trans)
  
  # Initialize VI state
  K <- 2
  phi <- matrix(1 / K, p, K)
  tau_k <- tau_init
  sigma2 <- sigma2_init
  lambda <- rep(1, p)
  mu <- matrix(0, p, K)
  v <- matrix(1, p, K)
  beta_hat <- rep(0, p)
  
  # VI loop
  for(iter in 1:max_iter){
    
    beta_old <- beta_hat
    rho_old <- rho
    u <- as.vector(R %*% beta_hat)
    
    # Coordinate updates
    for(j in 1:p){
      
      old_beta <- beta_hat[j]
      b_tilde <- b[j] - (u[j] - R[j, j] * old_beta)
      
      # Slab posterior
      for(k in 1:K){
        prior_var <- tau_k[k] / lambda[j]
        v[j, k] <- 1 / (n * R[j, j] / sigma2 + 1 / prior_var)
        mu[j, k] <- v[j, k] * (n * b_tilde / sigma2)
      }
      
      # Cis/trans responsibility
      log_phi <- numeric(K)
      
      for(k in 1:K){
        prior_var <- tau_k[k] / lambda[j]
        log_phi[k] <- log(pi_mat[j, k] + 1e-16) +
          0.5 * log(v[j, k] / prior_var) +
          0.5 * (mu[j, k]^2 / v[j, k])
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
    
    # Global sparsity
    A_rho <- a_rho + sum(r)
    B_rho <- b_rho + p - sum(r)
    logit_rho <- digamma(A_rho) - digamma(B_rho)
    rho <- A_rho / (A_rho + B_rho)
    
    # Second moments and local precision
    Eb2 <- mu^2 + v
    Ej2 <- r * rowSums(phi * Eb2)
    
    lambda <- (a_lambda + 1) / (b_lambda + Ej2)
    lambda <- pmin(pmax(lambda, 1e-3), 1e3)
    
    # Slab variance
    for(k in 1:K){
      weight <- r * phi[, k]
      shape <- tau_shape + 0.5 * sum(weight)
      rate <- tau_rate + 0.5 * sum(weight * Ej2)
      tau_k[k] <- rate / shape
    }
    
    # Noise variance
    beta_var <- pmax(Ej2 - beta_hat^2, 0)
    
    sigma2_new <- (
      sum(y^2) -
        2 * n * sum(b * beta_hat) +
        n * sum(beta_hat * (R %*% beta_hat)) +
        n * sum(beta_var)
    ) / n
    
    sigma2 <- 0.9 * sigma2 + 0.1 * max(sigma2_new, 1e-6)
    
    # Convergence
    diff_beta <- mean(abs(beta_hat - beta_old))
    diff_rho <- abs(rho - rho_old)
    
    cat(
      "iter", iter,
      "| beta diff", diff_beta,
      "| rho", rho,
      "| rho diff", diff_rho,
      "| tau", paste(round(tau_k, 6), collapse = ", "),
      "\n"
    )
    
    if(diff_beta < tol && diff_rho < tol) break
  }
  
  # Output
  gamma <- cbind(
    spike = 1 - r,
    cis = r * phi[, 1],
    trans = r * phi[, 2]
  )
  
  active <- r > 0.1
  S <- sum(Ej2[active])
  M <- sum(beta_hat[active]^2)
  xi <- sqrt(S / M)
  
  beta_xi <- xi * beta_hat
  beta_corrected <- beta_xi / pmax(r, 0.5)
  beta_conditional <- rowSums(phi * mu)
  
  list(
    beta = beta_hat,
    beta_xi = beta_xi,
    beta_conditional = beta_conditional,
    gamma = gamma,
    r = r,
    phi = phi,
    rho = rho,
    rho_A = A_rho,
    rho_B = B_rho,
    xi = xi,
    lambda = lambda,
    tau = tau_k,
    mu = mu,
    v = v,
    sigma2 = sigma2,
    R = R,
    b = b
  )
}
