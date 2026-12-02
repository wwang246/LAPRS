simulate_pqtl_data_ldblocks <- function(n = 10000, p = 2000, genotype_model = c("gaussian", "dosage"),
                                        mean_n_causal_cis = 3, mean_n_causal_trans = 50,
                                        cis_effect_sd = 0.5, trans_effect_sd = 0.3,
                                        annotation_model = c("exponential", "logistic"),
                                        annotation_alpha = 1.5, annotation_kappa = 3e5,
                                        annotation_cis_max = 0.95, noise_h2 = 0.7,
                                        n_blocks = 22, n_chr = 22, block_length_range = c(2.5e5, 2e6),
                                        block_density_sdlog = 0.75, min_block_snps = 20, max_block_snps = 2500,
                                        block_gap_range = c(1e5, 1e6), 
                                        ld_decay_scale = 1, ld_short_range = c(2.5e4, 1e5), ld_long_range  = c(1.5e5, 5e5),
                                        ld_long_weight_range = c(0.05, 0.25), signed_ld = TRUE, seed = 1){
  
  set.seed(seed)
  genotype_model <- match.arg(genotype_model)
  annotation_model <- match.arg(annotation_model)

  ##### Safety checks #####
  stopifnot(n > 1, p > 1,
            mean_n_causal_cis >= 0,
            mean_n_causal_trans >= 0,
            noise_h2 > 0, noise_h2 < 1,
            annotation_kappa > 0, annotation_cis_max > 0, annotation_cis_max <= 1,
            n_chr >= 1, n_blocks >= 1,
            min_block_snps >= 1, max_block_snps >= min_block_snps,
            ld_decay_scale >= 0)
  
  if(p < n_blocks * min_block_snps){
    stop("p is too small for the requested n_blocks and ", "min_block_snps. Need at least ",
         n_blocks * min_block_snps, " SNPs.")
  }
  
  if(p > n_blocks * max_block_snps){
    stop("p is too large for the requested n_blocks and ", "max_block_snps. Maximum possible is ",
         n_blocks * max_block_snps, " SNPs.")
  }

  # Helper: draw from a Poisson distribution truncated to [min_n, max_n]
  # Accommodates causal count exceeding the number of available latent cis/trans variants
  
  rpois_truncated <- function(lambda, max_n, min_n = 0L){
    max_n <- as.integer(max_n)
    min_n <- as.integer(min_n)
    
    if(max_n <= 0L){return(0L)}
    min_n <- min(min_n, max_n)
    if(lambda <= 0){return(as.integer(min_n))}
    
    support <- seq.int(min_n, max_n)
    
    # log scale for numerical stability
    log_prob <- dpois(support, lambda = lambda, log = TRUE)
    prob <- exp(log_prob - max(log_prob))
    
    sample(support, size = 1L, replace = FALSE, prob = prob)
  }
  
  ##### Approximate autosomal chromosome lengths #####
  # Assign blocks at reasonable genomic coordinates
  
  chr_lengths_hg19 <- c(249250621, 243199373, 198022430, 191154276, 180915260,
                        171115067, 159138663, 146364022, 141213431, 135534747,
                        135006516, 133851895, 115169878, 107349540, 102531392,
                        90354753, 81195210, 78077248, 59128983, 63025520,
                        48129895, 51304566)
  if(n_chr <= 22){
    chr_lengths <- chr_lengths_hg19[seq_len(n_chr)]
  }else{
    chr_lengths <- rep(median(chr_lengths_hg19), n_chr)
  }
  
  ##### Assign LD blocks to chromosomes #####
  # If n_blocks >= n_chr, every chromosome gets at least one block before additional blocks are assigned

  if(n_blocks >= n_chr){
    block_chr <- c(seq_len(n_chr), sample(seq_len(n_chr), n_blocks - n_chr, replace = TRUE))
  }else{
    block_chr <- sample(seq_len(n_chr), n_blocks, replace = FALSE)
  }
  block_chr <- sample(block_chr, length(block_chr), replace = FALSE) #randomize order
  
  # Generate heterogeneous physical block lengths
  block_length <- round(exp(runif(n_blocks, log(block_length_range[1]), log(block_length_range[2]))))
  
  ##### Generate heterogeneous SNP density #####
  density_multiplier <- rlnorm(n_blocks, meanlog = 0, sdlog = block_density_sdlog)
  allocation_weight <- block_length * density_multiplier
  allocation_weight <- allocation_weight / sum(allocation_weight)

  # Begin by guaranteeing the minimum number per block
  block_n_snps <- rep(min_block_snps, n_blocks)
  remaining <- p - sum(block_n_snps)

  if(remaining > 0){
    extra <- as.vector(rmultinom(1, size = remaining, prob = allocation_weight))
    block_n_snps <- block_n_snps + extra
  }
  
  # Enforce maximum block size by redistributing excess SNPs
  repeat{
    over <- which(block_n_snps > max_block_snps)
    
    if(length(over) == 0){ 
      break 
    }
    excess <- sum(block_n_snps[over] - max_block_snps)
    block_n_snps[over] <- max_block_snps
    available <- which(block_n_snps < max_block_snps)
    
    if(length(available) == 0){
      stop("Cannot redistribute SNPs without exceeding ", "max_block_snps.")
    }
    capacity <- max_block_snps - block_n_snps[available]
    prob <- allocation_weight[available] * capacity
    prob <- prob / sum(prob)
    add <- as.vector(rmultinom(1, size = excess, prob = prob))
    block_n_snps[available] <- block_n_snps[available] + add
  }
  
  # Numerical / allocation invariant
  stopifnot(sum(block_n_snps) == p)
  
  ##### Assign blocks at physical BP positions #####
  # Blocks assigned to the same chromosome are kept non-overlapping and separated by a physical gap

  block_start <- integer(n_blocks)
  block_end <- integer(n_blocks)
  
  for(chr in sort(unique(block_chr))){
    idx_blocks <- which(block_chr == chr)
    
    # Random ordering of blocks along chromosome
    idx_blocks <- idx_blocks[sample.int(length(idx_blocks))]
    gaps <- if(length(idx_blocks) > 1){
      round(runif(length(idx_blocks) - 1, block_gap_range[1], block_gap_range[2]))
    }else{
      numeric(0)
    }
    required_span <- sum(block_length[idx_blocks]) + sum(gaps)
    if(required_span >= chr_lengths[chr]){
      stop("Generated LD blocks do not fit on chromosome ", chr, ". Reduce block length or number of blocks.")
    }
    offset <- sample.int(chr_lengths[chr] - required_span, 1)
    current_start <- offset
    
    for(ii in seq_along(idx_blocks)){
      b <- idx_blocks[ii]
      block_start[b] <- current_start
      block_end[b] <- current_start + block_length[b] - 1L
      
      if(ii < length(idx_blocks)){
        current_start <- block_end[b] + gaps[ii] + 1L
      }
    }
  }
  if(any(block_start == 0) || any(block_end == 0)){
    stop("At least one LD block was not assigned a genomic position.")
  }
  stopifnot(all(block_end - block_start + 1L == block_length))
  
  ##### Generate SNP positions within blocks #####
  # Uniform positions within each block + heterogeneous block densities

  snp_chr <- integer(p)
  snp_pos <- integer(p)
  snp_block <- integer(p)
  
  cursor <- 1L
  for(b in seq_len(n_blocks)){
    m <- block_n_snps[b]
    
    if(m > block_length[b]){
      stop("Block ", b, " contains more SNPs than available unique BP positions.")
    }
    local_pos <- sort(sample.int(block_length[b], m, replace = FALSE))
    idx <- cursor:(cursor + m - 1L)
    snp_chr[idx] <- block_chr[b]
    snp_pos[idx] <- block_start[b] + local_pos - 1L
    snp_block[idx] <- b
    cursor <- cursor + m
  }
  
  # Put variants in genomic order
  genomic_order <- order(snp_chr, snp_pos)
  snp_chr <- snp_chr[genomic_order]
  snp_pos <- snp_pos[genomic_order]
  snp_block <- snp_block[genomic_order]
  snp_id <- paste0("rs_sim_", seq_len(p))
  
  ##### Generate latent Gaussian genotypes using BP-based LD #####
  
  Z <- matrix(0, nrow = n, ncol = p)
  
  # Store realized block-specific LD parameters
  block_lambda_short <- numeric(n_blocks)
  block_lambda_long  <- numeric(n_blocks)
  block_long_weight  <- numeric(n_blocks)
  
  for(b in seq_len(n_blocks)){
    idx_block <- which(snp_block == b)
    m_block <- length(idx_block)
    if(m_block == 0){next}
    
    # Independent case
    if(m_block == 1 || ld_decay_scale == 0){
      Z[, idx_block] <- matrix(rnorm(n * m_block), nrow = n, ncol = m_block)
      block_lambda_short[b] <- 0
      block_lambda_long[b] <- 0
      block_long_weight[b] <- 0
      next
    }
    # Block-specific LD parameters
    lambda_short <- exp(runif(1, log(ld_short_range[1]), log(ld_short_range[2]))) * ld_decay_scale
    lambda_long <- exp(runif(1, log(ld_long_range[1]), log(ld_long_range[2]))) * ld_decay_scale
    long_weight <- runif(1, ld_long_weight_range[1], ld_long_weight_range[2])
    block_lambda_short[b] <- lambda_short
    block_lambda_long[b] <- lambda_long
    block_long_weight[b] <- long_weight
    
    # Pairwise BP distance
    bp <- snp_pos[idx_block]
    D <- abs(outer(bp, bp, "-"))
    
    # Two-scale exponential LD kernel: Mixture of positive-definite exponential kernels is positive definite
    Sigma_block <- (1 - long_weight) * exp(-D / lambda_short) + long_weight * exp(-D / lambda_long)
    
    # Random allele coding direction: changes correlation signs but preserves positive definiteness
    if(signed_ld){
      allele_sign <- sample(c(-1, 1), m_block, replace = TRUE)
      Sigma_block <- Sigma_block * tcrossprod(allele_sign)
    }
    diag(Sigma_block) <- 1
    
    # Small numerical ridge for Cholesky stability
    diag(Sigma_block) <- diag(Sigma_block) + 1e-8
    L_block <- chol(Sigma_block)
    Z[, idx_block] <- matrix(rnorm(n * m_block), nrow = n, ncol = m_block) %*% L_block
  }

  ##### Convert latent Gaussian genotypes to requested form #####
  maf <- NULL
  if(genotype_model == "gaussian"){
    X_ref <- Z
  }else{
    maf <- rbeta(p, 0.5, 2)
    maf <- pmax(pmin(maf, 0.5), 0.01)
    G <- matrix(0L, nrow = n, ncol = p)
    
    for(j in seq_len(p)){
      f <- maf[j]
      t0 <- qnorm((1 - f)^2)
      t1 <- qnorm((1 - f)^2 + 2 * f * (1 - f))
      zj <- Z[, j]
      G[zj >= t0, j] <- 1L
      G[zj >= t1, j] <- 2L
    }
    X_ref <- G
  }
  colnames(X_ref) <- snp_id
  
  # Standardize genotype matrix
  X <- scale(X_ref)
  if(anyNA(X)){
    stop("NA values appeared after genotype standardization, ", "possibly because a simulated SNP was monomorphic.")
  }
  colnames(X) <- snp_id
  
  # Observed LD matrix
  R <- crossprod(X) / n
  
  ##### LD diagnostics #####
  
  offdiag <- R[upper.tri(R)]
  
  dosage_stats <- c(
    mean = mean(offdiag),
    median = median(offdiag),
    sd = sd(offdiag),
    abs_mean = mean(abs(offdiag)),
    abs_median = median(abs(offdiag)),
    max = max(offdiag),
    min = min(offdiag)
  )
  
  bp_bins <- c(0, 1e4, 2.5e4, 5e4, 1e5, 2.5e5, 5e5, 1e6, Inf)
  ld_decay_list <- list()
  
  for(b in seq_len(n_blocks)){
    idx <- which(snp_block == b)
    if(length(idx) < 2){next}
    
    # Limit diagnostic calculation for very large blocks
    if(length(idx) > 500){
      idx_diag <- sort(sample(idx, 500, replace = FALSE))
    }else{
      idx_diag <- idx
    }
    bp <- snp_pos[idx_diag]
    Rb <- R[idx_diag, idx_diag, drop = FALSE]
    D <- abs(outer(bp, bp, "-"))
    keep <- upper.tri(D)
    d <- D[keep]
    rr <- Rb[keep]
    bin <- cut(d, breaks = bp_bins, include.lowest = TRUE, right = FALSE)
    tmp <- aggregate(abs(rr), by = list(distance_bin = bin), FUN = mean)
    colnames(tmp)[2] <- "mean_abs_r"
    tmp$block <- b
    ld_decay_list[[as.character(b)]] <- tmp
  }
  dosage_stats_bp <- if(length(ld_decay_list) > 0){
    do.call(rbind, ld_decay_list)
  }else{
    NULL
  }
  
  ##### Choose target gene #####
  
  gene_block <- sample(seq_len(n_blocks), 1, prob = block_n_snps)
  idx_gene_block <- which(snp_block == gene_block)
  gene_pos <- sample(snp_pos[idx_gene_block], 1)
  gene_chr <- block_chr[gene_block]
  
  # Physical distance to target gene
  same_chr <- (snp_chr == gene_chr)
  distance_to_gene <- rep(Inf, p)
  distance_to_gene[same_chr] <- abs(snp_pos[same_chr] - gene_pos)
  
  # True probabilistic cis / trans annotation
  pi_cis_true <- numeric(p)
  if(annotation_model == "exponential"){
    pi_cis_true[same_chr] <- annotation_cis_max * exp(-distance_to_gene[same_chr] / annotation_kappa)
  }else{
    pi_cis_true[same_chr] <- plogis(annotation_alpha - distance_to_gene[same_chr] / annotation_kappa)
  }
  pi_cis_true[!same_chr] <- 0
  pi_trans_true <- 1 - pi_cis_true
  
  # Sample true latent annotation
  annotation_true <- ifelse(runif(p) < pi_cis_true, 1L, 2L)
  if(any(annotation_true[!same_chr] == 1L)){
    stop("A cross-chromosome SNP was incorrectly assigned cis.")
  }
  cis_idx <- which(annotation_true == 1L)
  trans_idx <- which(annotation_true == 2L)
  
  # Generate causality conditional on latent annotation
  n_available_cis <- length(cis_idx)
  n_available_trans <- length(trans_idx)
  
  min_cis <- if(mean_n_causal_cis > 0 && n_available_cis > 0){1L}else{0L}
  
  n_causal_cis_realized <- rpois_truncated(
    lambda = mean_n_causal_cis,
    max_n = n_available_cis,
    min_n = min_cis
  )
  
  n_causal_trans_realized <- rpois_truncated(
    lambda = mean_n_causal_trans,
    max_n = n_available_trans,
    min_n = 0L
  )
  
  ##### Sample causal variants from the corresponding latent pools #####
  
  causal_cis <- if(n_causal_cis_realized > 0L){
    sort(sample(cis_idx, size = n_causal_cis_realized, replace = FALSE))
  }else{
    integer(0)
  }
  causal_trans <- if(n_causal_trans_realized > 0L){
    sort(sample(trans_idx, size = n_causal_trans_realized, replace = FALSE))
  }else{
    integer(0)
  }
  
  # Causal indicator
  active_true <- integer(p)
  active_true[causal_cis] <- 1L
  active_true[causal_trans] <- 1L
  
  # Require at least one causal variant overall
  if(sum(active_true) == 0L){
    if(n_available_cis > 0L){
      j_force <- sample(cis_idx, 1L)
      causal_cis <- j_force
      n_causal_cis_realized <- 1L
    }else{
      j_force <- sample(trans_idx, 1L)
      causal_trans <- j_force
      n_causal_trans_realized <- 1L
    }
    active_true[j_force] <- 1L
  }
  
  if(sum(active_true) == 0){
    j_force <- sample(seq_len(p), 1)
    active_true[j_force] <- 1L
    
    if(annotation_true[j_force] == 1L){
      causal_cis <- sort(unique(c(causal_cis, j_force)))
    }else{
      causal_trans <- sort(unique(c(causal_trans, j_force)))
    }
  }
  
  # True three-state class
  class_true <- rep(0L, p)
  class_true[causal_cis] <- 1L
  class_true[causal_trans] <- 2L
  
  # Conditional latent annotation truth
  phi_true <- matrix(0, nrow = p, ncol = 2)
  colnames(phi_true) <- c("cis", "trans")
  phi_true[annotation_true == 1L, "cis"] <- 1
  phi_true[annotation_true == 2L, "trans"] <- 1
  
  # Full spike / cis / trans truth
  gamma_true <- matrix(0, nrow = p, ncol = 3)
  colnames(gamma_true) <- c("spike", "cis", "trans")
  
  gamma_true[active_true == 0L, "spike"] <- 1
  gamma_true[causal_cis, "cis"] <- 1
  gamma_true[causal_trans, "trans"] <- 1
  
  # True effects
  beta_true <- rep(0, p)
  if(length(causal_cis) > 0){
    beta_true[causal_cis] <- rnorm(length(causal_cis), mean = 0, sd = cis_effect_sd)
  }
  if(length(causal_trans) > 0){
    beta_true[causal_trans] <- rnorm(length(causal_trans), mean = 0, sd = trans_effect_sd)
  }
  names(beta_true) <- snp_id
  
  # Genetic signal
  signal <- as.vector(X %*% beta_true)
  signal_var <- var(signal)
  if(!is.finite(signal_var) || signal_var <= 0){
    stop("Genetic signal variance is zero or non-finite.")
  }
  
  # Residual variance for target h2
  sigma2 <- signal_var * (1 - noise_h2) / noise_h2
  
  # Phenotype
  y <- signal + rnorm(n, mean = 0, sd = sqrt(sigma2))
  y <- as.vector(scale(y))
  
  # GWAS-ready summary quantity
  b <- as.vector(crossprod(X, y) / n)
  names(b) <- snp_id
  
  # Architecture diagnostics
  n_true_cis <- sum(annotation_true == 1L)
  n_true_trans <- sum(annotation_true == 2L)
  n_causal_cis <- length(causal_cis)
  n_causal_trans <- length(causal_trans)
  realized_cis_active_prop <- if(n_true_cis > 0){ n_causal_cis / n_true_cis} else {NA_real_}
  realized_trans_active_prop <- if(n_true_trans > 0){ n_causal_trans / n_true_trans} else {NA_real_}
  
  # Block metadata
  block_metadata <- data.frame(
    block = seq_len(n_blocks),
    chr = block_chr,
    start = block_start,
    end = block_end,
    length_bp = block_length,
    n_snps = block_n_snps,
    density_multiplier = density_multiplier,
    lambda_short = block_lambda_short,
    lambda_long = block_lambda_long,
    long_weight = block_long_weight
  )
  
  return(
    list(
      # genotype / phenotype
      X = X,
      G = X_ref,
      y = y,
      
      # SNP information
      snp_id = snp_id,
      snp_chr = snp_chr,
      snp_pos = snp_pos,
      snp_block = snp_block,
      maf = maf,
      
      # LD-block information
      n_blocks = n_blocks,
      block_metadata = block_metadata,
      block_n_snps = block_n_snps,
      block_chr = block_chr,
      block_start = block_start,
      block_end = block_end,
      
      # LD parameters
      noise_h2 = noise_h2,
      ld_decay_scale = ld_decay_scale,
      ld_short_range = ld_short_range,
      ld_long_range = ld_long_range,
      ld_long_weight_range =
        ld_long_weight_range,
      
      # LD diagnostics
      R = R,
      dosage_stats = dosage_stats,
      dosage_stats_bp = dosage_stats_bp,
      
      # target gene
      gene_block = gene_block,
      gene_chr = gene_chr,
      gene_pos = gene_pos,
      same_chr = same_chr,
      distance_to_gene = distance_to_gene,
      
      # annotation probabilities
      pi_cis_true = pi_cis_true,
      pi_trans_true = pi_trans_true,
      
      # sampled annotation
      annotation_true = annotation_true,
      cis_idx = cis_idx,
      trans_idx = trans_idx,
      
      # causal/not causal
      active_true = active_true,
      
      # causal variants
      causal_cis = causal_cis,
      causal_trans = causal_trans,
      
      # truth
      class_true = class_true,
      phi_true = phi_true,
      gamma_true = gamma_true,
      beta_true = beta_true,
      
      # summary statistics
      b = b,
      
      # dimensions
      n = n,
      p = p,
      
      # annotation settings
      annotation_model = annotation_model,
      annotation_alpha = annotation_alpha,
      annotation_kappa = annotation_kappa,
      annotation_cis_max = annotation_cis_max,
      
      # requested architecture
      # cis_prop = cis_prop,
      # trans_prop = trans_prop,
      cis_effect_sd = cis_effect_sd,
      trans_effect_sd = trans_effect_sd,
      mean_n_causal_cis = mean_n_causal_cis,
      mean_n_causal_trans = mean_n_causal_trans,
      
      # realized architecture
      n_true_cis = n_true_cis,
      n_true_trans = n_true_trans,
      n_available_cis = n_available_cis,
      n_available_trans = n_available_trans,
      
      n_causal_cis = n_causal_cis,
      n_causal_trans = n_causal_trans,
      
      causal_fraction = (n_causal_cis + n_causal_trans) / p,
      realized_cis_active_prop =
        realized_cis_active_prop,
      
      realized_trans_active_prop =
        realized_trans_active_prop,
      
      # phenotype diagnostics
      signal_var = signal_var,
      sigma2 = sigma2,
      
      mean_ld = mean(abs(R[upper.tri(R)]))
    ))
}
