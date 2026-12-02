################################################################################
# Environment configuration
#
# LAPRS_PLATFORM controls which filesystem/software configuration is used.
# Accepted values:
#   "longleaf" : UNC Longleaf cluster
#   "local"    : local workstation
#   "auto"     : detect Longleaf when available; otherwise use local settings
#
# LAPRS_SOURCE_DIR: path to the root of the LAPRS repository, i.e. the directory 
# containing LAPRS/, simulations/, plots/, and real_data_analysis/.
#
# Examples:
#   Sys.setenv(LAPRS_PLATFORM = "longleaf")
#   Sys.setenv(LAPRS_PLATFORM = "local")
#   Sys.setenv(LAPRS_SOURCE_DIR = "/path/to/LAPRS")
################################################################################

platform <- Sys.getenv("LAPRS_PLATFORM", "auto")
if(!platform %in% c("auto", "longleaf", "local")){
  stop("platform must be \"auto\", \"longleaf\", or \"local\".")
}
source_dir <- Sys.getenv("LAPRS_SOURCE_DIR", getwd())
source(file.path(source_dir, "simulations", "methods_compare_helper_functions.R"))
METHODS_CFG <- make_methods_config(platform) # from methods_compare_helper_functions.R

source(file.path(source_dir, "LAPRS", "LAPRS.R"))
source(file.path(source_dir, "simulations", "simulate_pqtl_data_ldblocks.R"))

if(!requireNamespace("reticulate", quietly = TRUE)) stop("Package 'reticulate' is required for VIPRS.")
Sys.setenv(RETICULATE_PYTHON = METHODS_CFG$viprs_python)
library(reticulate)

quiet_r <- function(expr){
  result <- NULL
  capture.output(capture.output(result <- eval.parent(substitute(expr)), type = "message"), type = "output")
  result
}

quiet_viprs <- function(expr){
  py_run_string("
import os, sys
_old_stdout, _old_stderr = sys.stdout, sys.stderr
sys.stdout, sys.stderr = open(os.devnull, 'w'), open(os.devnull, 'w')
")
  on.exit(py_run_string("
sys.stdout.close(); sys.stderr.close()
sys.stdout, sys.stderr = _old_stdout, _old_stderr
"), add = TRUE)
  eval.parent(substitute(expr))
}

make_parameter_sets <- function(seeds = 1:100){
  list(
    variants = list(p_values = c(500,1000,2000,5000), h2_values = .25,
                    ld_decay_scales = .25, n_total = 10000, seeds = seeds),
    heritability = list(p_values = 2000, h2_values = c(.1,.25,.5,.75),
                        ld_decay_scales = .25, n_total = 10000, seeds = seeds),
    ld = list(p_values = 2000, h2_values = .25,
              ld_decay_scales = c(0,.1,.25,.5), n_total = 10000, seeds = seeds),
    sample_size = list(p_values = 2000, h2_values = .25,
                       ld_decay_scales = .25, n_total = c(2000,5000,10000,20000), seeds = seeds),
    polygenicity = list(
      p_values = 2000, h2_values = .25, ld_decay_scales = .25, n_total = 10000,
      gene_structure = matrix(c(5,50,.5,.3, 10,100,.35,.2, 5,50,.5,.15),
                              nrow = 3, byrow = TRUE), seeds = seeds
    ),
    prior_sensitivity = list(
      p_values = 2000, h2_values = .25, ld_decay_scales = .25, n_total = 10000,
      alpha_cis_values = c(.5,1.5,2.2), kappa_values = c(5e4,1.5e5,3e5), seeds = seeds
    )
  )
}

expand_spec <- function(spec){
  grid <- expand.grid(
    p = spec$p_values, h = spec$h2_values, ld = spec$ld_decay_scales, nval = spec$n_total,
    alpha = if(is.null(spec$alpha_cis_values)) 1.5 else spec$alpha_cis_values,
    kappa = if(is.null(spec$kappa_values)) 1.5e5 else spec$kappa_values,
    seed = spec$seeds, KEEP.OUT.ATTRS = FALSE
  )
  gs <- if(is.null(spec$gene_structure)) matrix(c(5,50,.5,.3), nrow = 1) else spec$gene_structure
  gs <- data.frame(mean_n_causal_cis = gs[,1], mean_n_causal_trans = gs[,2],
                   cis_effect_sd = gs[,3], trans_effect_sd = gs[,4])
  merge(grid, gs, by = NULL)
}

timed <- function(expr){
  t0 <- Sys.time()
  value <- eval.parent(substitute(expr))
  list(value = value, time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

score_beta <- function(beta, X_test, y_test, g_true_test, oracle_r2){
  pred <- as.numeric(X_test %*% beta)
  y_r2 <- cor(pred, y_test)^2
  c(y_r2 = y_r2, g_r2 = cor(pred, g_true_test)^2, oracle_efficiency = y_r2 / oracle_r2)
}

select_grid <- function(beta_grid, G_test, y_test){
  pred <- G_test %*% beta_grid
  r2 <- apply(pred, 2, function(x) cor(x, y_test)^2)
  beta_grid[, which.max(r2)]
}

make_diagnostics <- function(sim, fit, p, h, ld, alpha, kappa, seed, X_test, y_test){
  null_idx <- which(sim$beta_true == 0)
  causal_idx <- which(sim$beta_true != 0)
  pred_class <- ifelse(fit$phi[,1] > fit$phi[,2], "cis", "trans")
  
  data.frame(
    n = sim$n, p = p, h2 = h, ld_decay_scale = ld, alpha_cis = alpha, kappa = kappa, seed = seed,
    laprs_r2 = cor(X_test %*% fit$beta, y_test)^2, rho_hat = fit$rho,
    gamma_spike = mean(fit$gamma[,"spike"]), gamma_cis = mean(fit$gamma[,"cis"]),
    gamma_trans = mean(fit$gamma[,"trans"]), expected_nonnull = sum(fit$r),
    true_nonnull = sum(sim$beta_true != 0), mean_r = mean(fit$r),
    mean_nonnull_prob_null = mean(fit$r[null_idx]),
    mean_nonnull_prob_causal = mean(fit$r[causal_idx]),
    mean_nonnull_prob_cis_causal = if(length(sim$causal_cis)) mean(fit$r[sim$causal_cis]) else NA_real_,
    mean_nonnull_prob_trans_causal = if(length(sim$causal_trans)) mean(fit$r[sim$causal_trans]) else NA_real_,
    mean_phi_cis_on_cis_causal = if(length(sim$causal_cis)) mean(fit$phi[sim$causal_cis,1]) else NA_real_,
    mean_phi_trans_on_trans_causal = if(length(sim$causal_trans)) mean(fit$phi[sim$causal_trans,2]) else NA_real_,
    cis_accuracy = if(length(sim$causal_cis)) mean(pred_class[sim$causal_cis] == "cis") else NA_real_,
    trans_accuracy = if(length(sim$causal_trans)) mean(pred_class[sim$causal_trans] == "trans") else NA_real_,
    tau_cis = fit$tau[1], tau_trans = fit$tau[2], sigma2 = fit$sigma2, xi = fit$xi
  )
}

make_metadata <- function(sim, row, oracle_r2, metrics){
  bm <- sim$block_metadata
  data.frame(
    seed = row$seed, alpha_cis = row$alpha, kappa = row$kappa,
    n = sim$n, p = sim$p, n_blocks = sim$n_blocks, h2 = sim$noise_h2,
    ld_decay_scale = sim$ld_decay_scale,
    ld_short_min = sim$ld_short_range[1], ld_short_max = sim$ld_short_range[2],
    ld_long_min = sim$ld_long_range[1], ld_long_max = sim$ld_long_range[2],
    ld_long_weight_min = sim$ld_long_weight_range[1], ld_long_weight_max = sim$ld_long_weight_range[2],
    min_block_snps = min(bm$n_snps), median_block_snps = median(bm$n_snps),
    mean_block_snps = mean(bm$n_snps), max_block_snps = max(bm$n_snps),
    min_block_length_bp = min(bm$length_bp), median_block_length_bp = median(bm$length_bp),
    mean_block_length_bp = mean(bm$length_bp), max_block_length_bp = max(bm$length_bp),
    gene_chr = sim$gene_chr, gene_pos = sim$gene_pos, gene_block = sim$gene_block,
    mean_n_causal_cis = sim$mean_n_causal_cis, mean_n_causal_trans = sim$mean_n_causal_trans,
    cis_effect_sd = sim$cis_effect_sd, trans_effect_sd = sim$trans_effect_sd,
    n_true_cis = sim$n_true_cis, n_true_trans = sim$n_true_trans,
    n_causal_cis = sim$n_causal_cis, n_causal_trans = sim$n_causal_trans,
    n_causal_total = sim$n_causal_cis + sim$n_causal_trans,
    realized_cis_active_prop = sim$realized_cis_active_prop,
    realized_trans_active_prop = sim$realized_trans_active_prop,
    mean_ld = sim$mean_ld, signal_var = sim$signal_var, sigma2 = sim$sigma2,
    oracle_r2 = oracle_r2,
    laprs_y_r2 = metrics$laprs["y_r2"], laprs_g_r2 = metrics$laprs["g_r2"],
    laprs_oracle_efficiency = metrics$laprs["oracle_efficiency"],
    sbayesr_y_r2 = metrics$sbayesr["y_r2"], sbayesr_g_r2 = metrics$sbayesr["g_r2"],
    sbayesr_oracle_efficiency = metrics$sbayesr["oracle_efficiency"],
    prscs_y_r2 = metrics$prscs["y_r2"], prscs_g_r2 = metrics$prscs["g_r2"],
    prscs_oracle_efficiency = metrics$prscs["oracle_efficiency"],
    lassosum2_y_r2 = metrics$lassosum2["y_r2"], lassosum2_g_r2 = metrics$lassosum2["g_r2"],
    lassosum2_oracle_efficiency = metrics$lassosum2["oracle_efficiency"],
    ldpred2_y_r2 = metrics$ldpred2["y_r2"], ldpred2_g_r2 = metrics$ldpred2["g_r2"],
    ldpred2_oracle_efficiency = metrics$ldpred2["oracle_efficiency"],
    viprs_y_r2 = metrics$viprs["y_r2"], viprs_g_r2 = metrics$viprs["g_r2"],
    viprs_oracle_efficiency = metrics$viprs["oracle_efficiency"]
  )
}

run_simulations <- function(parameter_list, output_dir = METHODS_CFG$work_dir,
                            output_prefix = "LAPRS_simulation"){
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  metadata_all <- diagnostics_all <- list()
  time_all <- list()
  run_id <- 0L
  
  for(spec in parameter_list){
    scenarios <- expand_spec(spec)
    
    for(ii in seq_len(nrow(scenarios))){
      row <- scenarios[ii,]
      run_id <- run_id + 1L
      message("Run ", run_id, ": p=", row$p, ", h2=", row$h, ", LD=", row$ld,
              ", n=", row$nval, ", alpha=", row$alpha, ", kappa=", row$kappa, ", seed=", row$seed)
      
      sim <- simulate_pqtl_data_ldblocks(
        n = row$nval, p = row$p, mean_n_causal_cis = row$mean_n_causal_cis,
        mean_n_causal_trans = row$mean_n_causal_trans, cis_effect_sd = row$cis_effect_sd,
        trans_effect_sd = row$trans_effect_sd, noise_h2 = row$h,
        ld_decay_scale = row$ld, genotype_model = "dosage", seed = row$seed
      )
      
      set.seed(row$seed)
      train_idx <- sample(seq_len(nrow(sim$X)), round(.8 * nrow(sim$X)))
      test_idx <- setdiff(seq_len(nrow(sim$X)), train_idx)
      G_train <- sim$G[train_idx,,drop = FALSE]; G_test <- sim$G[test_idx,,drop = FALSE]
      X_train <- sim$X[train_idx,,drop = FALSE]; X_test <- sim$X[test_idx,,drop = FALSE]
      y_train <- sim$y[train_idx]; y_test <- sim$y[test_idx]
      
      sumstats <- make_summary_statistics(
        G_train, y_train, paste0("rs_sim_", seq_len(ncol(G_train))), sim$snp_chr, sim$snp_pos,
        "C", "G", METHODS_CFG$work_dir
      )
      make_bfiles(sim, G_train, y_train)
      g_true_test <- as.numeric(X_test %*% sim$beta_true)
      oracle_r2 <- cor(g_true_test, y_test)^2
      
      laprs <- timed(quiet_r(fit_identifiable(X_train, y_train, sim, row$alpha, row$kappa)))
      sbayesr <- timed(quiet_r(fit_sbayesr(sumstats, row$seed)))
      prep_prscs(sim, sumstats)
      prscs <- timed(quiet_r(fit_prscs(G_train, sumstats, row$seed)))
      lassosum2 <- timed(quiet_r(fit_lassosum2(sim, sumstats)))
      ldpred2 <- timed(quiet_r(fit_ldpred2(sim, sumstats)))
      viprs <- timed(quiet_viprs(fit_viprs(sim, sumstats, G_train, G_test)))
      
      beta <- list(
        laprs = laprs$value$beta,
        sbayesr = sbayesr$value$A1Effect,
        prscs = prscs$value$ALIGNED_BETA,
        lassosum2 = select_grid(lassosum2$value, G_test, y_test),
        ldpred2 = select_grid(ldpred2$value, G_test, y_test),
        viprs = viprs$value
      )
      metrics <- lapply(beta, score_beta, X_test = G_test, y_test = y_test,
                        g_true_test = g_true_test, oracle_r2 = oracle_r2)
      metrics$laprs <- score_beta(beta$laprs, X_test, y_test, g_true_test, oracle_r2)
      
      diagnostics_all[[run_id]] <- make_diagnostics(
        sim, laprs$value, row$p, row$h, row$ld, row$alpha, row$kappa, row$seed, X_test, y_test
      )
      metadata_all[[run_id]] <- make_metadata(sim, row, oracle_r2, metrics)
      time_all[[run_id]] <- data.frame(
        laprs_time = laprs$time, lassosum2_time = lassosum2$time, ldpred2_time = ldpred2$time,
        prscs_time = prscs$time, sbayesr_time = sbayesr$time, viprs_time = viprs$time
      )
      
      metadata_out <- cbind(rbindlist(metadata_all, fill = TRUE), rbindlist(time_all, fill = TRUE))
      diagnostics_out <- rbindlist(diagnostics_all, fill = TRUE)
      fwrite(metadata_out, file.path(output_dir, paste0(output_prefix, "_metadata.csv")))
      fwrite(diagnostics_out, file.path(output_dir, paste0(output_prefix, "_diagnostics.csv")))
    }
  }
  
  list(diagnostics_all = rbindlist(diagnostics_all, fill = TRUE),
       simulation_metadata = cbind(rbindlist(metadata_all, fill = TRUE), rbindlist(time_all, fill = TRUE)))
}

# Canonical defaults. For the historical Longleaf extension use seeds <- 51:100;
# for only groups 5-6 use groups <- c("polygenicity", "prior_sensitivity").
seeds <- 1:100
groups <- names(make_parameter_sets(seeds))
parameter_sets <- make_parameter_sets(seeds)
results <- run_simulations(parameter_sets[groups])

save(results, file = file.path(METHODS_CFG$work_dir, "LAPRS_results.Rdata"))
