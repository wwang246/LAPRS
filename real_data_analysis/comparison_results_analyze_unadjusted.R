################################################################################
# Final real-data evaluation using unadjusted protein outcomes
#
# Methods: SBayesR, PRS-CS, lassosum2, LDpred2, VIPRS
#
# Primary metrics:
#   test correlation
#   test R^2 = correlation^2
#
# Grid methods are evaluated by five-fold cross-fitting within the independent
# evaluation cohort. Single-model methods are evaluated directly.
################################################################################

library(bigsnpr)
library(data.table)

BASE <- "/path/to/project/Protein_PRS/methods/genotype_data"
BASE2 <- "/path/to/work/protein_temp"

EVAL_DIR <- file.path(BASE2, "comparison_evaluation_unadjusted_cv")
dir.create(EVAL_DIR, recursive = TRUE, showWarnings = FALSE)

proteins <- c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4")
old_proteins <- c("GDF15", "IL6R", "PCSK9", "SHBG")
new_proteins <- c("ANGPTL3", "APOE", "CCL4")

# Grid-model selection is cross-fitted within the independent evaluation
# cohort. Each participant is evaluated using a grid model selected without
# using that participant's outcome.
CV_FOLDS <- 5L
CV_SEED <- 20260926L

## Select exactly one protein. Priority is:
##   1. first command-line argument
##   2. SLURM_ARRAY_TASK_ID
##   3. an existing object named `arrayid` (useful when sourcing interactively)
args <- commandArgs(trailingOnly = TRUE)

if(length(args) >= 1L){
  arrayid <- suppressWarnings(as.integer(args[[1L]]))
}else if(nzchar(Sys.getenv("SLURM_ARRAY_TASK_ID"))){
  arrayid <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")))
}else if(exists("arrayid", inherits = TRUE)){
  arrayid <- suppressWarnings(as.integer(get("arrayid", inherits = TRUE)))
}else{
  stop("Supply arrayid 1-7 as the first argument, set SLURM_ARRAY_TASK_ID, ",
       "or define arrayid before sourcing this script.")
}

if(length(arrayid) != 1L || is.na(arrayid) || arrayid < 1L || arrayid > length(proteins)){
  stop("arrayid must be one integer from 1 to ", length(proteins), ".")
}
protein_to_run <- proteins[[arrayid]]
cat("Selected arrayid", arrayid, "->", protein_to_run, "\n")

# Load train/test genotype objects
obj_train <- snp_attach(file.path(BASE, "train.rds"))
obj_test <- snp_attach(file.path(BASE, "tune.rds"))

G_train <- obj_train$genotypes
G_test <- obj_test$genotypes

map_train <- obj_train$map
map_test <- obj_test$map

fam_train <- obj_train$fam
fam_test <- obj_test$fam

stopifnot(identical(map_train$marker.ID, map_test$marker.ID))
cat("Train genotype:", nrow(G_train), "x", ncol(G_train), "\n")
cat("Test genotype:", nrow(G_test), "x", ncol(G_test), "\n")

# Load original train/test FAM files
ukb_fam_train <- read.table(file.path(BASE, "ukb_hm3_mega_pca_prot_train.fam"),
                            quote = "\"", comment.char = "")
ukb_fam_test <- read.table(file.path(BASE, "ukb_hm3_mega_pca_prot_tune.fam"),
                           quote = "\"", comment.char = "")

stopifnot(nrow(ukb_fam_train) == nrow(G_train), nrow(ukb_fam_test) == nrow(G_test))
stopifnot(all(as.character(ukb_fam_train$V2) == as.character(fam_train$sample.ID)),
          all(as.character(ukb_fam_test$V2) == as.character(fam_test$sample.ID)))

# Reconstruct HM3 SNP mapping
hm3_ids <- fread(file.path(BASE, "hm3_snps.txt"), header = FALSE)[[1]]
x_col <- match(hm3_ids, map_train$marker.ID)

stopifnot(!anyNA(x_col), length(x_col) == 1168588L)

hm3_test_map <- data.table(
  SNP = map_test$marker.ID[x_col],
  x_col = x_col,
  A1 = map_test$allele1[x_col],
  A2 = map_test$allele2[x_col]
)
cat("HM3 SNPs mapped:", nrow(hm3_test_map), "\n")

# Load full protein phenotype data
pheno_env <- new.env()
load("/path/to/project/Protein_PRS/pre_processing/data/prot_pheno_v1.Rdata", envir = pheno_env)

prot_pheno_v1 <- pheno_env$prot_pheno_v1
if(is.null(prot_pheno_v1)){
  stop("prot_pheno_v1 was not found in prot_pheno_v1.Rdata")
}

# Protein-specific unadjusted phenotype loader
get_real_pheno <- function(protein){
  protein_lower <- tolower(protein)
  protein_col <- paste0("olink_instance_0.", protein_lower)
  
  if(!protein_col %in% colnames(prot_pheno_v1)){
    stop("Phenotype column not found: ", protein_col)
  }
  required_cols <- c(names(prot_pheno_v1)[2L], protein_col)
  missing_cols <- setdiff(required_cols, names(prot_pheno_v1))
  
  if(length(missing_cols) > 0L){
    stop("Missing phenotype column(s): ", paste(missing_cols, collapse = ", "))
  }
  y_data <- as.data.frame(prot_pheno_v1[, required_cols, drop = FALSE])
  
  names(y_data)[1L] <- "IID"
  y_data$IID <- as.character(y_data$IID)
  if(anyDuplicated(y_data$IID)){
    stop("Duplicate IID values found in prot_pheno_v1.")
  }
  
  ind_train <- match(as.character(ukb_fam_train$V1), y_data$IID)
  ind_test <- match(as.character(ukb_fam_test$V1), y_data$IID)
  
  # NA match indices deliberately yield NA outcomes, preserving one phenotype
  # entry for every genotype row and therefore the original row order.
  protein_values <- suppressWarnings(as.numeric(y_data[[protein_col]]))
  
  y_train_vec <- protein_values[ind_train]
  y_test_vec <- protein_values[ind_test]
  
  if(!is.finite(sd(y_train_vec, na.rm = TRUE)) || sd(y_train_vec, na.rm = TRUE) <= 0){
    stop("Unadjusted training phenotype has invalid variance for ", protein)
  }
  
  train_obs_idx <- which(is.finite(y_train_vec))
  test_obs_idx <- which(is.finite(y_test_vec))
  
  stopifnot(length(y_train_vec) == nrow(G_train), length(y_test_vec) == nrow(G_test))
  
  list(protein = protein, protein_col = protein_col, outcome_definition = "unadjusted_observed_protein",
       y_train_vec = y_train_vec, y_test_vec = y_test_vec, train_obs_idx = train_obs_idx, test_obs_idx = test_obs_idx,
       n_train_complete = length(train_obs_idx), n_test_complete = length(test_obs_idx))
}

# Align SNP effects to genotype allele1
align_effects <- function(SNP, EA, beta){
  
  SNP <- as.character(SNP)
  EA <- as.character(EA)
  beta <- as.matrix(beta)
  ind <- match(SNP, map_test$marker.ID)
  keep <- which(!is.na(ind))
  
  SNP <- SNP[keep]
  EA <- EA[keep]
  beta <- beta[keep, , drop = FALSE]
  ind <- ind[keep]
  
  geno_A1 <- as.character(map_test$allele1[ind])
  geno_A2 <- as.character(map_test$allele2[ind])
  
  same <- EA == geno_A1
  reverse <- EA == geno_A2
  compatible <- same | reverse
  
  cat("SNPs matched =", length(keep), "| allele-compatible =", sum(compatible), "| same =", sum(same), "| reverse =", sum(reverse), "\n")
  
  SNP <- SNP[compatible]
  ind <- ind[compatible]
  beta <- beta[compatible, , drop = FALSE]
  reverse <- reverse[compatible]
  beta[reverse,] <- -beta[reverse, , drop = FALSE]
  
  list(SNP = SNP, x_col = ind, beta = beta)
}

# Score one or multiple beta vectors: missing test genotypes are imputed using training means, test genotypes are centered by those same training means.
score_beta_matrix <- function(aligned, train_obs_idx, test_obs_idx, chunk_size = 500L, 
                              standardize_genotypes = FALSE){
  
  beta <- aligned$beta
  score_cols <- aligned$x_col
  n_snp <- length(score_cols)
  n_models <- ncol(beta)
  n_test <- length(test_obs_idx)
  stopifnot(nrow(beta) == n_snp)
  
  valid_models <- colSums(!is.finite(beta)) == 0L
  cat("Candidate models =", n_models, "| finite models =", sum(valid_models), "\n")
  pred <- matrix(NA_real_, nrow = n_test, ncol = n_models)
  
  if(!any(valid_models)){return(pred)}
  
  beta_valid <- beta[, valid_models, drop = FALSE]
  pred_valid <- matrix(0, nrow = n_test, ncol = ncol(beta_valid))
  
  starts <- seq(1L, n_snp, by = chunk_size)
  for(b in seq_along(starts)){
    i1 <- starts[b]
    i2 <- min(i1 + chunk_size - 1L, n_snp)
    ii <- i1:i2
    cols <- score_cols[ii]
    
    X_train <- G_train[train_obs_idx, cols]
    train_mean <- colMeans(X_train, na.rm = TRUE)
    train_mean[!is.finite(train_mean)] <- 0
    
    if(standardize_genotypes){
      train_sd <- apply(X_train, 2L, sd, na.rm = TRUE)
      
      # Monomorphic or otherwise invalid columns receive unit scale. Their
      # centered dosages are zero, so they make no contribution to the PRS.
      train_sd[!is.finite(train_sd) | train_sd <= 0] <- 1
    }
    
    X_test <- G_test[test_obs_idx, cols]
    miss <- which(is.na(X_test), arr.ind = TRUE)
    
    if(nrow(miss) > 0L){
      X_test[miss] <- train_mean[miss[, 2L]]
    }
    
    X_test <- sweep(X_test, 2L, train_mean, "-")
    
    if(standardize_genotypes){
      X_test <- sweep(X_test, 2L, train_sd, "/")
    }
    
    pred_valid <- pred_valid + X_test %*% beta_valid[ii, , drop = FALSE]
    rm(X_train, X_test)
    
    if(b == 1L || b %% 250L == 0L || b == length(starts)){
      cat("Scoring block", b, "/", length(starts), "\n")
    }
  }
  
  pred[, valid_models] <- pred_valid
  pred
}

# Performance metrics
get_prediction_metrics <- function(pred, y){
  
  pred <- as.matrix(pred)
  out <- vector("list", ncol(pred))
  for(j in seq_len(ncol(pred))){
    p <- pred[, j]
    keep <- (is.finite(p) & is.finite(y))
    if(sum(keep) < 3L){
      out[[j]] <- data.table(model = j, test_cor = NA_real_, test_r2 = NA_real_, n_test_observed = sum(keep))
      next
    }
    test_cor <- cor(p[keep], y[keep])
    out[[j]] <- data.table(model = j, test_cor = test_cor, test_r2 = test_cor^2, n_test_observed = sum(keep))
  }
  rbindlist(out)
}

# Cross-fitted selection for methods with tuning grids: candidate effect estimates 
# were fitted using the training cohort. Within the independent test cohort, each 
# held-out fold is scored using the candidate selected on the other folds.

crossfit_grid_selection <- function(pred, y, grid, selection_label, n_folds = CV_FOLDS, seed = CV_SEED){
  
  pred <- as.matrix(pred)
  y <- as.numeric(y)
  grid <- as.data.table(grid)
  
  if(nrow(pred) != length(y)){
    stop("Prediction rows do not match outcome length.")
  }
  if(ncol(pred) != nrow(grid)){
    stop("Prediction columns do not match tuning-grid rows.")
  }
  if(!"model" %in% names(grid)){
    grid[, model := seq_len(.N)]
  }
  if(!identical(as.integer(grid$model), seq_len(ncol(pred)))){
    stop("Tuning-grid model numbers must match prediction columns 1, ..., M.")
  }
  
  observed <- which(is.finite(y))
  if(length(observed) < max(10L, 2L * n_folds)){
    stop("Too few observed test outcomes for cross-fitted selection.")
  }
  
  n_folds <- min(as.integer(n_folds), length(observed))
  set.seed(as.integer(seed))
  fold_id <- rep(NA_integer_, length(y))
  fold_id[observed] <- sample(rep(seq_len(n_folds), length.out = length(observed)))
  pred_crossfit <- rep(NA_real_, length(y))
  fold_results <- vector("list", n_folds)
  failed_reason <- NULL
  
  for(k in seq_len(n_folds)){
    tune_idx <- observed[fold_id[observed] != k]
    assess_idx <- observed[fold_id[observed] == k]
    tuning_cor <- vapply(seq_len(ncol(pred)), function(j){
      keep <- tune_idx[is.finite(pred[tune_idx, j])]
      if(length(keep) < 3L || !is.finite(sd(pred[keep, j])) || sd(pred[keep, j]) <= 0){
        return(NA_real_)
      }
      cor(pred[keep, j], y[keep])
    }, numeric(1L))
    
    valid <- which(is.finite(tuning_cor) & tuning_cor > 0)
    
    if(length(valid) == 0L){
      failed_reason <- paste0("no_positive_candidate_in_cv_fold_", k)
      break
    }
    
    best_model <- valid[which.max(tuning_cor[valid])]
    tune_score <- pred[tune_idx, best_model]
    score_mean <- mean(tune_score, na.rm = TRUE)
    score_sd <- sd(tune_score, na.rm = TRUE)
    
    if(!is.finite(score_sd) || score_sd <= 0){
      failed_reason <- paste0("invalid_selected_score_sd_in_cv_fold_", k)
      break
    }
    
    # Standardize the selected score using moments from the tuning folds: predictions from different selected grid models 
    # are made comparable when the held-out folds are concatenated.
    pred_crossfit[assess_idx] <- (pred[assess_idx, best_model] - score_mean) / score_sd
    
    fold_row <- data.table(fold = k, model = best_model, tuning_cor = tuning_cor[best_model], n_tuning = length(tune_idx), 
                           n_assessment = length(assess_idx), score_mean = score_mean, score_sd = score_sd)
    fold_results[[k]] <- merge(fold_row, grid, by = "model", all.x = TRUE, sort = FALSE)
  }
  
  if(!is.null(failed_reason)){
    failed <- data.table(model = NA_integer_, test_cor = NA_real_, test_r2 = NA_real_, n_test_observed = length(observed), selection = paste0(selection_label, "_failed_", failed_reason), cv_folds = n_folds, cv_seed = as.integer(seed), selected_models = NA_character_)
    return(list(pred = NULL, metrics = failed, fold_selection = rbindlist(fold_results, fill = TRUE), fold_id = fold_id))
  }
  fold_selection <- rbindlist(fold_results, fill = TRUE)
  metrics <- get_prediction_metrics(pred = matrix(pred_crossfit, ncol = 1L), y = y)
  
  metrics[, model := NA_integer_]
  metrics[, selection := selection_label]
  metrics[, cv_folds := n_folds]
  metrics[, cv_seed := as.integer(seed)]
  metrics[, selected_models := paste(fold_selection$model, collapse = ",")]
  
  list(pred = pred_crossfit, metrics = metrics, fold_selection = fold_selection, fold_id = fold_id)
}

# Load fitted method objects
load_method_objects <- function(protein){
  if(protein %in% old_proteins){
    fit_base <- BASE
    fit_suffix <- ""
  }else if(protein %in% new_proteins){
    fit_base <- BASE2
    fit_suffix <- "2"
  }else{
    stop("Unknown protein: ", protein)
  }
  
  read_required_fit <- function(method_dir, method_tag){
    fit_file <- file.path(fit_base, method_dir, "results", protein, paste0(protein, "_", method_tag, "_fit", fit_suffix, ".rds"))
    if(!file.exists(fit_file)){
      stop("Unadjusted fitted object not found: ", fit_file)
    }
    readRDS(fit_file)
  }
  obj_ldpred2 <- read_required_fit(method_dir = "ldpred2_lassosum2", method_tag = "ldpred2")
  obj_lasso <- read_required_fit(method_dir = "ldpred2_lassosum2", method_tag = "lassosum2")
  obj_sbayesr <- read_required_fit(method_dir = "sbayesr", method_tag = "sbayesr")
  
  # The fixed-phi-grid PRS-CS reruns for all seven proteins were saved under
  # BASE2 with the fit2 suffix, including the original four proteins.
  prscs_file <- file.path(BASE2, "prscs", "results", protein, paste0(protein, "_prscs_fit2.rds"))
  
  if(!file.exists(prscs_file)){
    # Preserve support for the original, non-phi defined, single-model PRS-CS object.
    prscs_file <- file.path(fit_base, "prscs", "results", protein, paste0(protein, "_prscs_fit", fit_suffix, ".rds"))
  }
  if(!file.exists(prscs_file)){
    stop("Unadjusted PRS-CS fitted object not found: ", prscs_file)
  }
  obj_prscs <- readRDS(prscs_file)
  
  if(protein %in% old_proteins){
    viprs_dir <- file.path(BASE, "viprs", "results", protein)
    viprs_manifest_candidates <- file.path(viprs_dir, paste0(protein, c("_viprs_fit.rds", "_viprs_fit2.rds")))
  }else{
    viprs_dir <- file.path(BASE2, "viprs", "results_unadj", protein)
    viprs_manifest_candidates <- file.path(viprs_dir, paste0(protein, "_viprs_fit_unadj.rds"))
  }
  viprs_manifest_file <- viprs_manifest_candidates[file.exists(viprs_manifest_candidates)][1L]
  
  # The small VIPRS RDS is a manifest. Keep evaluation possible when the command-line fit exists but the manifest is
  # absent, because the authoritative weights are in VIPRS_EM.fit.gz.
  if(length(viprs_manifest_file) > 0L && !is.na(viprs_manifest_file)){
    obj_viprs <- readRDS(viprs_manifest_file)
  }else{
    obj_viprs <- list(protein = protein, method = "VIPRS", output_dir = viprs_dir)
  }
  list(LDpred2 = obj_ldpred2, lassosum2 = obj_lasso, SBayesR = obj_sbayesr, PRSCS = obj_prscs, VIPRS = obj_viprs)
}

# Evaluate SBayesR
evaluate_sbayesr <- function(obj, pheno){
  
  cat("\nSBayesR\n")
  raw <- as.data.table(obj$raw)
  aligned <- align_effects(SNP = raw$Name, EA = raw$A1, beta = raw$A1Effect)
  
  pred <- score_beta_matrix(aligned = aligned, train_obs_idx = pheno$train_obs_idx, 
                            test_obs_idx = pheno$test_obs_idx, standardize_genotypes = FALSE)
  metrics <- get_prediction_metrics(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx])
  
  metrics[, protein := pheno$protein]
  metrics[, method := "SBayesR"]
  metrics[, selection := "single_model"]
  
  list(pred = pred[, 1L], metrics = metrics)
}

# Evaluate PRS-CS
evaluate_prscs <- function(obj, pheno){
  
  cat("\nPRS-CS\n")
  is_phi_grid <- (!is.null(obj$beta_grid) && !is.null(obj$grid_param))
  if(is_phi_grid){
    if(!"a1" %in% names(obj$matched)){
      stop("PRS-CS phi-grid object does not contain matched$a1.")
    }
    aligned <- align_effects(SNP = obj$SNP, EA = obj$matched$a1, beta = obj$beta_grid)
  }else{
    raw <- as.data.table(obj$raw)
    aligned <- align_effects(SNP = raw$SNP, EA = raw$A1, beta = raw$BETA)
  }
  
  pred <- score_beta_matrix(aligned = aligned, train_obs_idx = pheno$train_obs_idx, test_obs_idx = pheno$test_obs_idx, standardize_genotypes = FALSE)
  metrics <- get_prediction_metrics(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx])
  
  if(is_phi_grid){
    grid <- as.data.table(obj$grid_param)
    
    if(!"model" %in% names(grid)){
      grid[, model := seq_len(.N)]
    }
    if(nrow(grid) != ncol(pred)){
      stop("PRS-CS grid_param rows do not match beta_grid columns.")
    }
    
    metrics <- merge(metrics, grid, by = "model", all.x = TRUE, sort = FALSE)
    metrics[, protein := pheno$protein]
    metrics[, method := "PRS-CS"]
    metrics[, selection := "phi_candidate"]
    
    cv <- crossfit_grid_selection(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx], grid = grid, selection_label = paste0("cv", CV_FOLDS, "_phi_crossfit"))
    
    best <- copy(cv$metrics)
    best[, protein := pheno$protein]
    best[, method := "PRS-CS"]
    best[, phi := NA_real_]
    best_pred <- cv$pred
    
    return(list(pred = best_pred, pred_grid = pred, grid_metrics = metrics, fold_selection = cv$fold_selection, fold_id = cv$fold_id, best = best, metrics = best))
  }
  
  metrics[, protein := pheno$protein]
  metrics[, method := "PRS-CS"]
  metrics[, selection := "single_model_legacy"]
  metrics[, phi := NA_real_]
  
  list(pred = pred[, 1L], pred_grid = pred, grid_metrics = metrics, best = metrics, metrics = metrics)
}

# Evaluate lassosum2
evaluate_lassosum2 <- function(obj, pheno){
  
  cat("\nlassosum2\n")
  if(!"a1" %in% names(obj$matched)){
    stop("lassosum2 matched object does not contain a1.")
  }
  aligned <- align_effects(SNP = obj$SNP, EA = obj$matched$a1, beta = obj$beta_grid)
  pred <- score_beta_matrix(aligned = aligned, train_obs_idx = pheno$train_obs_idx,
                            test_obs_idx = pheno$test_obs_idx, standardize_genotypes = FALSE)
  metrics <- get_prediction_metrics(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx])
  grid <- as.data.table(obj$grid_param)
  grid[, model := seq_len(.N)]
  
  metrics <- merge(metrics, grid, by = "model", all.x = TRUE, sort = FALSE)
  metrics[, protein := pheno$protein]
  metrics[, method := "lassosum2"]
  metrics[, selection := "grid_candidate"]
  
  cv <- crossfit_grid_selection(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx], grid = grid, selection_label = paste0("cv", CV_FOLDS, "_grid_crossfit"))
  
  best <- copy(cv$metrics)
  best[, protein := pheno$protein]
  best[, method := "lassosum2"]
  
  list(pred = cv$pred, pred_grid = pred, grid_metrics = metrics, fold_selection = cv$fold_selection, 
       fold_id = cv$fold_id, best = best)
}

# Evaluate LDpred2: snp_ldsc and the documented snp_ldsc2 fallback when 0 < h2 <= 1. Other initializations are excluded.
evaluate_ldpred2 <- function(obj, pheno){
  
  cat("\nLDpred2\n")
  supported_h2_method <- (length(obj$h2_method) == 1L && obj$h2_method %in% c("snp_ldsc", "snp_ldsc2"))
  valid_h2 <- (length(obj$h2_est) == 1L && is.finite(obj$h2_est) && obj$h2_est > 0 && obj$h2_est <= 1 && supported_h2_method)

  if(!valid_h2){
    cat("LDpred2 excluded for", pheno$protein, "| h2 =", obj$h2_est, "| method =", obj$h2_method, "\n")
    failed <- data.table(protein = pheno$protein, method = "LDpred2",
                         selection = "failed_or_unsupported_initialization",
                         model = NA_integer_, test_cor = NA_real_, test_r2 = NA_real_,
                         n_test_observed = length(pheno$test_obs_idx),
                         h2_est = obj$h2_est, h2_method = obj$h2_method,
                         h2_is_fallback = identical(obj$h2_method, "snp_ldsc2"))
    return(list(pred_grid = NULL, grid_metrics = NULL, best = failed))
  }
  if(!"a1" %in% names(obj$matched)){
    stop("LDpred2 matched object does not contain a1.")
  }
  
  aligned <- align_effects(SNP = obj$SNP, EA = obj$matched$a1, beta = obj$beta_grid)
  pred <- score_beta_matrix(aligned = aligned, train_obs_idx = pheno$train_obs_idx, 
                            test_obs_idx = pheno$test_obs_idx, standardize_genotypes = FALSE)
  metrics <- get_prediction_metrics(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx])
  grid <- as.data.table(obj$grid_param)
  grid[, model := seq_len(.N)]
  
  metrics <- merge(metrics, grid, by = "model", all.x = TRUE, sort = FALSE)
  metrics[, protein := pheno$protein]
  metrics[, method := "LDpred2"]
  metrics[, selection := "grid_candidate"]
  metrics[, h2_est := obj$h2_est]
  metrics[, h2_method := obj$h2_method]
  metrics[, h2_is_fallback := obj$h2_method == "snp_ldsc2"]
  
  selection_label <- if(obj$h2_method == "snp_ldsc2"){
    paste0("cv", CV_FOLDS, "_grid_crossfit_fallback_h2")
  }else{
    paste0("cv", CV_FOLDS, "_grid_crossfit")
  }
  
  cv <- crossfit_grid_selection(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx], grid = grid, selection_label = selection_label)
  
  best <- copy(cv$metrics)
  best[, protein := pheno$protein]
  best[, method := "LDpred2"]
  best[, h2_est := obj$h2_est]
  best[, h2_method := obj$h2_method]
  best[, h2_is_fallback := obj$h2_method == "snp_ldsc2"]
  
  list(pred = cv$pred, pred_grid = pred, grid_metrics = metrics, 
       fold_selection = cv$fold_selection, fold_id = cv$fold_id, best = best)
}

# Evaluate VIPRS
# VIPRS exports dosage-scale BETA values relative to A1. Score using raw allele-aligned dosages after training-mean centering
evaluate_viprs <- function(obj, pheno){
  
  cat("\nVIPRS\n")
  failed_result <- function(reason){
    failed <- data.table(protein = pheno$protein, method = "VIPRS", selection = reason, model = NA_integer_, test_cor = NA_real_, test_r2 = NA_real_, n_test_observed = length(pheno$test_obs_idx), converged = FALSE, viprs_h2_sum = NA_real_, n_fit_snps = NA_integer_, n_aligned_snps = NA_integer_)
    list(pred = NULL, metrics = failed, fit_file = NULL, hyp_file = NULL, raw = NULL, hyperparameters = NULL)
  }

  output_dir <- obj$output_dir
  if(is.null(output_dir) || !dir.exists(output_dir)){
    return(failed_result("missing_output_directory"))
  }
  
  fit_files <- list.files(output_dir, pattern = paste0("^", pheno$protein, "VIPRS_EM\\.fit\\.gz$"), full.names = TRUE)
  hyp_files <- list.files(output_dir, pattern = paste0("^", pheno$protein, "VIPRS_EM\\.hyp$"), full.names = TRUE)
  
  if(length(fit_files) != 1L){
    cat("VIPRS fit file count =", length(fit_files), "\n")
    return(failed_result("missing_or_ambiguous_fit_file"))
  }
  if(length(hyp_files) != 1L){
    cat("VIPRS hyp file count =", length(hyp_files), "\n")
    return(failed_result("missing_or_ambiguous_hyp_file"))
  }
  
  fit_file <- fit_files[[1L]]
  hyp_file <- hyp_files[[1L]]
  hyp <- fread(hyp_file)
  
  required_hyp_cols <- c("Parameter", "Value", "Chromosome")
  if(!all(required_hyp_cols %in% names(hyp))){
    return(failed_result("invalid_hyp_file_columns"))
  }
  
  hyp[, Value := as.numeric(Value)]
  h2 <- hyp[Parameter == "Heritability"]
  residual_var <- hyp[Parameter == "Residual_variance"]
  elbo <- hyp[Parameter == "ELBO"]
  
  hyp_is_valid <- (nrow(h2) == 22L && nrow(residual_var) == 22L && nrow(elbo) == 22L && all(is.finite(h2$Value)) && all(h2$Value >= 0 & h2$Value <= 1) && all(is.finite(residual_var$Value)) && all(residual_var$Value > 0) && all(is.finite(elbo$Value)))
  log_files <- unique(c(obj$log_file, file.path(output_dir, paste0(pheno$protein, "VIPRS_EM.log"))))
  log_files <- log_files[!is.na(log_files) & file.exists(log_files)]
  failure_pattern <- paste(c("Maximum iterations reached without convergence", "objective \\(ELBO\\) is decreasing", "Estimated heritability is out of bounds", "Residual variance estimate is negative", "Objective \\(ELBO\\) is undefined", "The MSE is negative", "Traceback \\(most recent call last\\)"), collapse = "|")
  has_failure_message <- FALSE
  
  if(length(log_files) > 0L){
    log_text <- unlist(lapply(log_files, readLines, warn = FALSE), use.names = FALSE)
    has_failure_message <- any(grepl(failure_pattern, log_text, ignore.case = TRUE))
  }
  
  if(!hyp_is_valid || has_failure_message){
    return(failed_result("failed_or_nonconverged_em"))
  }
  
  raw <- fread(cmd = paste("gzip -dc", shQuote(fit_file)), showProgress = TRUE)
  required_fit_cols <- c("SNP", "A1", "BETA")
  
  if(!all(required_fit_cols %in% names(raw))){
    stop("VIPRS fit is missing: ", paste(setdiff(required_fit_cols, names(raw)), collapse = ", "), ". Available columns: ", paste(names(raw), collapse = ", "))
  }
  
  if(anyDuplicated(raw$SNP)){
    stop("Duplicate SNP identifiers in VIPRS fit for ", pheno$protein)
  }
  
  aligned <- align_effects(SNP = raw$SNP, EA = toupper(raw$A1), beta = raw$BETA)
  if(length(aligned$x_col) == 0L){
    return(failed_result("no_allele_compatible_snps"))
  }
  
  pred <- score_beta_matrix(aligned = aligned, train_obs_idx = pheno$train_obs_idx,
                            test_obs_idx = pheno$test_obs_idx, standardize_genotypes = FALSE)
  metrics <- get_prediction_metrics(pred = pred, y = pheno$y_test_vec[pheno$test_obs_idx])
  
  metrics[, protein := pheno$protein]
  metrics[, method := "VIPRS"]
  metrics[, selection := "single_model_em"]
  metrics[, converged := TRUE]
  metrics[, viprs_h2_sum := sum(h2$Value)]
  metrics[, n_fit_snps := nrow(raw)]
  metrics[, n_aligned_snps := length(aligned$x_col)]
  
  list(pred = pred[, 1L], metrics = metrics, fit_file = fit_file, hyp_file = hyp_file, raw = raw, hyperparameters = hyp)
}

# Function for evaluating one protein
evaluate_real_protein <- function(protein){
  
  cat("\n============================================\n")
  cat("Evaluating", protein, "\n")
  cat("============================================\n")
  
  pheno <- get_real_pheno(protein)
  cat("Observed train N:", length(pheno$train_obs_idx), "\n")
  cat("Observed test N:", length(pheno$test_obs_idx), "\n")
  
  obj <- load_method_objects(protein)
  sbayesr <- evaluate_sbayesr(obj = obj$SBayesR, pheno = pheno)
  prscs <- evaluate_prscs(obj = obj$PRSCS, pheno = pheno)
  lasso <- evaluate_lassosum2(obj = obj$lassosum2, pheno = pheno)
  ldpred2 <- evaluate_ldpred2(obj = obj$LDpred2, pheno = pheno)
  viprs <- evaluate_viprs(obj = obj$VIPRS, pheno = pheno)
  
  summary_list <- list(sbayesr$metrics, prscs$best, lasso$best, ldpred2$best, viprs$metrics)
  summary_list <- summary_list[!vapply(summary_list, is.null, logical(1L))]
  summary <- rbindlist(summary_list, fill = TRUE)
  
  list(protein = protein, phenotype = pheno, summary = summary, sbayesr = sbayesr,
       prscs = prscs, lassosum2 = lasso, ldpred2 = ldpred2, viprs = viprs)
}

# Run one protein
protein <- protein_to_run

cat("\n\n############################################\n")
cat("Starting", protein, "\n")
cat("############################################\n")

error_file <- file.path(EVAL_DIR, paste0("real_data_method_performance_unadjusted_cv_", protein, "_error.tsv"))

result <- tryCatch(evaluate_real_protein(protein),
                   error = function(e){ error_table <- data.table(protein = protein, error = conditionMessage(e))
                   message("ERROR for ", protein, ": ", conditionMessage(e))
                   fwrite(error_table, error_file, sep = "\t")
                   NULL})

if(is.null(result)){
  stop("Evaluation failed for ", protein, ". See ", error_file, call. = FALSE)
}

# A successful rerun supersedes any earlier error marker.
if(file.exists(error_file)){
  unlink(error_file)
}

saveRDS(result, file.path(EVAL_DIR, paste0("performance_unadjusted_cv_", protein, ".rds")))
performance_summary <- copy(result$summary)

# Add missing optional columns before ordering the table
optional_defaults <- list(model = NA_integer_, phi = NA_real_, h2_est = NA_real_, h2_method = NA_character_, h2_is_fallback = NA,
                          converged = NA, viprs_h2_sum = NA_real_, n_fit_snps = NA_integer_, n_aligned_snps = NA_integer_,
                          cv_folds = NA_integer_, cv_seed = NA_integer_, selected_models = NA_character_)

for(nm in names(optional_defaults)){
  if(!nm %in% names(performance_summary)){
    set(performance_summary, j = nm, value = optional_defaults[[nm]])
  }
}

summary_columns <- c("protein", "method", "selection", "test_cor", "test_r2", "n_test_observed", names(optional_defaults))
required_missing <- setdiff(c("protein", "method", "selection", "test_cor", "test_r2", "n_test_observed"), names(performance_summary))

if(length(required_missing) > 0L){
  stop("Performance summary is missing required column(s): ", paste(required_missing, collapse = ", "))
}
performance_summary <- performance_summary[, ..summary_columns]
print(performance_summary)

# Save the protein-specific performance table
summary_file <- file.path(EVAL_DIR, paste0("real_data_method_performance_unadjusted_cv_", protein, ".tsv"))
fwrite(performance_summary, summary_file, sep = "\t")
cat("\nSaved successful result for ", protein, ":\n  ", summary_file, "\n", sep = "")
