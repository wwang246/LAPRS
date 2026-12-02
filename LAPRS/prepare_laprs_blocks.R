prepare_laprs_blocks <- function(G, y, obs_idx, variant_map, block_indices,
                                 gene_chr, gene_pos, alpha_cis = 1.5, kappa = 1.5e5,
                                 eps = 1e-8){
  
  obs_idx <- as.integer(obs_idx)
  y_obs <- as.numeric(y[obs_idx])
  
  if(anyNA(y_obs))
    stop("obs_idx contains individuals with missing y.")
  
  y_mean <- mean(y_obs)
  y_sd   <- sd(y_obs)
  
  if(!is.finite(y_sd) || y_sd <= 0) 
    stop("Protein phenotype has zero or invalid variance.")
  
  y_std <- (y_obs - y_mean) / y_sd
  n <- length(obs_idx)
  
  ##########################################################
  # PREPARE BLOCKS
  ##########################################################
  
  block_data <- vector("list", length(block_indices))
  names(block_data) <- names(block_indices)
  prep_start <- proc.time()[["elapsed"]]
  
  for(bb in seq_along(block_indices)){
    if(bb == 1L || bb %% 25L == 0L){
      elapsed <- proc.time()[["elapsed"]] - prep_start
      
      cat(
        "Preparing block",
        bb, "/", length(block_indices),
        "| SNPs:", length(block_indices[[bb]]),
        "| elapsed:", round(elapsed / 60, 2), "min",
        "\n"
      )
    }
    
    x_col <- as.integer(block_indices[[bb]])
    
    if(length(x_col) == 0L) next
    X_b <- as.matrix(G[obs_idx, x_col, drop = FALSE])    
    ## protein-specific genotype scaling
    x_mean <- colMeans(X_b, na.rm = TRUE)
    good_mean <- is.finite(x_mean)
    if(!all(good_mean)){
      X_b   <- X_b[, good_mean, drop = FALSE]
      x_col <- x_col[good_mean]
      x_mean <- x_mean[good_mean]
    }
    if(length(x_col) == 0L)
      next
    
    if(anyNA(X_b)){
      for(j in seq_len(ncol(X_b))){
        miss <- is.na(X_b[, j])
        if(any(miss)){
          X_b[miss, j] <- x_mean[j]
        }
      }
    }
    x_sd <- matrixStats::colSds(X_b)
    good_sd <- is.finite(x_sd) & x_sd > 0
    
    if(!all(good_sd)){
      X_b   <- X_b[, good_sd, drop = FALSE]
      x_col <- x_col[good_sd]
      x_mean <- x_mean[good_sd]
      x_sd   <- x_sd[good_sd]
    }
    
    if(length(x_col) == 0L)
      next
    
    ## standardize
    X_b <- sweep(X_b, 2, x_mean, "-")
    X_b <- sweep(X_b, 2, x_sd, "/")
    p_b <- ncol(X_b)
    
    ## ---------------------------------------------
    ## sufficient statistics
    ## ---------------------------------------------
    
    R_b <- crossprod(X_b) / n
    diag(R_b) <- diag(R_b) + eps
    b_b <- as.numeric(crossprod(X_b, y_std) / n)
    
    # Variant annotation
    mm <- variant_map[match(x_col, variant_map$x_col),]
    
    if(anyNA(mm$x_col)) stop("Some genotype columns were not found in variant_map.")
    
    snp_chr <- as.integer(mm$chr)
    snp_pos <- as.numeric(mm$pos)
    
    ## fixed cis/trans prior
    d <- rep(Inf, p_b)
    same_chr <- snp_chr == gene_chr
    
    d[same_chr] <- abs(snp_pos[same_chr] - gene_pos)
    pi_cis <- plogis(alpha_cis - d / kappa)
    pi_mat <- cbind(cis = pi_cis, trans = 1 - pi_cis)

    block_data[[bb]] <- list(x_col = x_col,
                             snp_chr = snp_chr,
                             snp_pos = snp_pos,
                             x_mean = x_mean,
                             x_sd = x_sd,
                             R = R_b,
                             b = b_b,
                             pi_mat = pi_mat)
    ## genotype block no longer needed
    rm(X_b)
  }
  
  ## remove empty/monomorphic blocks
  block_data <- block_data[!vapply(block_data, is.null, logical(1))]
  
  return(list(blocks = block_data,
              n = n,
              y_mean = y_mean,
              y_sd = y_sd,
              y_std = y_std,
              obs_idx = obs_idx))
}

