##############################
# Combined GWAS file
##############################
library(data.table)
BASE <- "/path/to/project/Protein_PRS/methods/genotype_data"
BASE2 <- "/path/to/work/protein_temp"

read_canonical <- function(protein, base_dir = BASE){
  
  f <- file.path(base_dir, "summary_stats", "canonical",  paste0(protein, "_hm3_canonical.tsv"))
  if(!file.exists(f)){stop("Canonical summary statistics not found: ", f)}
  ss <- fread(f)
  required <- c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N")
  missing_cols <- setdiff(required, names(ss))
  
  if(length(missing_cols) > 0L){
    stop("Missing required columns in ", protein, ": ", paste(missing_cols, collapse = ", "))
  }
  
  ss <- ss[, ..required]
  ## Coerce numeric fields BEFORE filtering.
  ss[, CHR := suppressWarnings(as.integer(CHR))]
  ss[, BP := suppressWarnings(as.integer(BP))]
  ss[, BETA := suppressWarnings(as.numeric(BETA))]
  ss[, SE := suppressWarnings(as.numeric(SE))]
  ss[, P := suppressWarnings(as.numeric(P))]
  ss[, N := suppressWarnings(as.integer(N))]
  ss <- ss[!is.na(SNP) & !is.na(CHR) & !is.na(BP) & !is.na(A1) & !is.na(A2) &
             is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P >= 0 &
             P <= 1 & is.finite(N) & N > 0]
  
  if(anyDuplicated(ss$SNP)){
    stop("Duplicated SNP IDs in canonical file for ", protein)
  }
  ss[]
}

###############
# SBayesR
###############

fit_sbayesr_real <- function(protein, base_dir = BASE, canonical_dir = BASE2, chain_length = 10000L, burn_in = 2000L, threads = 8L){
  
  ss <- read_canonical(protein = protein, base_dir = canonical_dir)
  ref_dir <- file.path(base_dir, "sbayesr", "reference", "ukbEUR_HM3")
  snp_info_file <- file.path(ref_dir, "snp.info")
  
  if(!file.exists(snp_info_file)){
    stop("SBayesR snp.info not found: ", snp_info_file)
  }
  
  snp_info <- fread(snp_info_file)
  out_dir <- file.path(canonical_dir, "sbayesr", "results", protein)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ref <- snp_info[, .(SNP = ID, REF_A1 = A1, REF_A2 = A2, freq = A1Freq)]
  m <- merge(ss, ref, by = "SNP", all = FALSE, sort = FALSE)
  same <-(m$A1 == m$REF_A1 & m$A2 == m$REF_A2)
  flip <-(m$A1 == m$REF_A2 & m$A2 == m$REF_A1)
  keep <- same | flip
  m <- m[keep]
  
  ## Recalculate after filtering so indexing is unambiguous
  flip_kept <-(m$A1 == m$REF_A2 & m$A2 == m$REF_A1)
  m[flip_kept, BETA := -BETA]
  m[flip_kept, freq := 1 - freq]
  ma <- m[, .(SNP, A1 = REF_A1, A2 = REF_A2, freq, b = BETA, se = SE, p = P, N)]
  message(protein, ": SBayesR matched ", nrow(ma), " SNPs to the EUR HM3 eigen reference.")
  ma_file <- file.path(out_dir, paste0(protein, ".ma"))
  fwrite(ma, ma_file, sep = " ", quote = FALSE, na = "NA")
  
  ## Step 1: QC + summary-stat imputation to the eigen reference
  impute_prefix <- file.path(out_dir, paste0(protein, "_imputed"))
  impute_log <- paste0(impute_prefix, ".log")
  cmd_impute <- paste("gctb", "--ldm-eigen", shQuote(ref_dir), "--gwas-summary", shQuote(ma_file), "--impute-summary", "--thread", threads, "--out", shQuote(impute_prefix))
  message("Running SBayesR summary-stat imputation for ", protein, "...")
  status1 <- system(paste(cmd_impute, ">", shQuote(impute_log), "2>&1"))
  if(status1 != 0L){
    stop("SBayesR summary-stat imputation failed for ", protein, ". See:\n", impute_log)
  }
  imputed_ma <- paste0(impute_prefix, ".imputed.ma")
  if(!file.exists(imputed_ma)){
    stop("Expected imputed summary file not produced:\n", imputed_ma)
  }
  
  ## Step 2: SBayesR
  out_prefix <- file.path(out_dir, protein)
  fit_log <- paste0(out_prefix, "_fit.log")
  cmd_fit <- paste("gctb", "--sbayes R", "--ldm-eigen", shQuote(ref_dir), "--gwas-summary", shQuote(imputed_ma), "--pi 0.95,0.02,0.02,0.01", "--gamma 0.0,0.01,0.1,1", "--hsq-percentage-model false", "--chain-length", chain_length, "--burn-in", burn_in, "--thread", threads, "--out", shQuote(out_prefix))
  message("Running SBayesR for ", protein, "...")
  status2 <- system(paste(cmd_fit, ">", shQuote(fit_log), "2>&1"))
  
  if(status2 != 0L){
    stop("SBayesR failed for ", protein, ". See:\n", fit_log)
  }
  
  snp_res_file <- paste0(out_prefix, ".snpRes")
  if(!file.exists(snp_res_file)){
    stop("SBayesR did not produce .snpRes:\n", snp_res_file)
  }
  res <- fread(snp_res_file)
  
  list(protein = protein, method = "SBayesR", SNP = res$SNP, raw = res, matched_n = nrow(ma), ma_file = ma_file, imputed_ma = imputed_ma, snpRes_file = snp_res_file)
}

####################
# LDpred2
####################

match_ldpred_ref <- function(protein, base_dir = BASE, canonical_dir = BASE2){
  
  ss <- read_canonical(protein, canonical_dir)
  map_ref <- readRDS(file.path(base_dir, "ldpred2_lassosum2", "ukbb_eur_hm3_map.rds"))
  
  ## bigsnpr convention:
  ## a0 = non-effect allele
  ## a1 = effect allele
  ss_match <- data.frame(
    chr     = ss$CHR,
    pos     = ss$BP,
    a0      = ss$A2,
    a1      = ss$A1,
    beta    = ss$BETA,
    beta_se = ss$SE,
    n_eff   = ss$N,
    rsid    = ss$SNP
  )
  m <- bigsnpr::snp_match(ss_match, map_ref, match.min.prop = 0)
  
  message(protein, ": matched ", nrow(m), " / ", nrow(ss), " SNPs to EUR HM3 LD reference.")
  if(nrow(m) == 0L){
    stop("No SNPs matched to LDpred2/lassosum2 reference.")
  }
  m
}

fit_ldpred2_real <- function(protein, base_dir = BASE, ncores = 8L, p_seq = signif(exp(seq(log(1e-5), log(1), length.out = 21)), 2), h2_mult = c(0.7, 1, 1.4), sparse = c(FALSE, TRUE), seed = 1L){

  corr <- readRDS(file.path(base_dir, "ldpred2_lassosum2", "ukbb_eur_hm3_corr.rds"))
  map_ref <- readRDS(file.path(base_dir, "ldpred2_lassosum2", "ukbb_eur_hm3_map.rds"))
  
  m <- match_ldpred_ref(protein = protein, base_dir = base_dir)
  ind <- m$`_NUM_ID_`
  if(anyNA(ind)){
    stop("Missing reference indices after snp_match().")
  }
  df_beta <- data.frame(beta = m$beta, beta_se = m$beta_se, n_eff = m$n_eff)
  
  ## Primary h2 estimate: standard LDSC using supplied LD scores
  ldsc <- bigsnpr::snp_ldsc(ld = map_ref$ld[ind], ld_size = nrow(map_ref), chi2 =(m$beta / m$beta_se)^2, sample_size = m$n_eff, blocks = NULL)
  if(is.atomic(ldsc)){
    h2_est <- unname(ldsc["h2"])
  } else{
    h2_est <- ldsc$h2
  }
  h2_method <- "snp_ldsc"
  message(protein, ": initial LDSC h2 = ", signif(h2_est, 5))
  
  ## Fallback if standard LDSC gives invalid / negative h2
  if(length(h2_est) != 1L || is.na(h2_est) || !is.finite(h2_est) || h2_est <= 0){
    message(protein, ": standard LDSC returned invalid h2; ", "trying snp_ldsc2().")
    ldsc2 <- bigsnpr::snp_ldsc2(corr = corr, df_beta = df_beta, ind.beta = ind, blocks = NULL, ncores = ncores)
    if(is.atomic(ldsc2)){
      h2_est <- unname(ldsc2["h2"])
    } else{
      h2_est <- ldsc2$h2
    }
    h2_method <- "snp_ldsc2"
    message(protein, ": snp_ldsc2 h2 = ", signif(h2_est, 5))
  }
  
  if(length(h2_est) != 1L || is.na(h2_est) || !is.finite(h2_est) || h2_est <= 0){
    stop("No valid positive LD-score h2 estimate for ", protein, ". Final estimate: ", paste(h2_est, collapse = ", "))
  }
  
  ## LDpred2-grid
  grid_param <- expand.grid(p = p_seq, h2 = h2_est * h2_mult, sparse = sparse)
  set.seed(seed)
  beta_grid <- bigsnpr::snp_ldpred2_grid(corr = corr, df_beta = df_beta, grid_param = grid_param, ind.corr = ind, ncores = ncores)
  
  list(protein = protein, method = "LDpred2", SNP = map_ref$rsid[ind], ind_ref = ind, beta_grid = beta_grid, grid_param = grid_param, h2_est = h2_est, h2_method = h2_method, matched = m)
}
###############
# Lassosum2
###############

fit_lassosum2_real <- function(protein, base_dir = BASE, ncores = 8L, delta = c(0.001, 0.01, 0.1, 1), nlambda = 30L){

  corr <- readRDS(file.path(base_dir, "ldpred2_lassosum2", "ukbb_eur_hm3_corr.rds"))
  map_ref <- readRDS(file.path(base_dir, "ldpred2_lassosum2", "ukbb_eur_hm3_map.rds"))
  
  m <- match_ldpred_ref(protein = protein, base_dir = base_dir)
  ind <- m$`_NUM_ID_`
  if(anyNA(ind)){
    stop("Missing reference indices after snp_match().")
  }
  
  df_beta <- data.frame(beta    = m$beta,
                        beta_se = m$beta_se,
                        n_eff   = m$n_eff)
  beta_grid <- bigsnpr::snp_lassosum2(corr = corr, df_beta = df_beta, delta = delta, nlambda = nlambda, ind.corr = ind, ncores = ncores)
  
  list(protein = protein, method = "lassosum2", SNP = map_ref$rsid[ind], ind_ref = ind, beta_grid = beta_grid, grid_param = attr(beta_grid, "grid_param"), matched = m)
}

#############
# PRS-CS
#############
fit_prscs_real <- function(protein, base_dir = BASE, canonical_dir = BASE2, seed = 1L, chromosomes = 1:22, prscs_path = "/home/user/PRScs/PRScs.py", python = "/home/user/.conda/envs/prscs/bin/python"){

  ss <- read_canonical(protein = protein, base_dir = canonical_dir)
  if(!file.exists(prscs_path)){
    stop("PRScs.py not found: ", prscs_path)
  }
  if(!file.exists(python)){
    stop("PRS-CS Python not found: ", python)
  }
  
  ref_dir <- file.path(base_dir, "ldblk_ukbb_eur", "ldblk_ukbb_eur")
  if(!dir.exists(ref_dir)){
    stop("PRS-CS EUR LD reference not found: ", ref_dir)
  }
  
  bim_prefix <- file.path(base_dir, "train_hm3")
  if(!file.exists(paste0(bim_prefix, ".bim"))){
    stop("BIM file not found: ", paste0(bim_prefix, ".bim"))
  }
  
  out_dir <- file.path(canonical_dir, "prscs", "results", protein)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ## PRS-CS summary statistics
  sst_file <- file.path(out_dir, paste0(protein, "_prscs.tsv"))
  fwrite(ss[, .(SNP, A1, A2, BETA, SE)], sst_file, sep = "\t")
  
  ## PRS-CS takes one GWAS sample size
  n_gwas <- as.integer(round(median(ss$N)))
  message(protein, ": PRS-CS n_gwas = ", n_gwas)
  
  result_files <- character(length(chromosomes))
  for(ii in seq_along(chromosomes)){
    chr <- chromosomes[ii]
    out_prefix <- file.path(out_dir, paste0(protein, "_chr", chr))
    log_file <- paste0(out_prefix, ".log")
    cmd <- paste(
      shQuote(python),
      shQuote(prscs_path),
      paste0("--ref_dir=", shQuote(ref_dir)),
      paste0("--bim_prefix=", shQuote(bim_prefix)),
      paste0("--sst_file=", shQuote(sst_file)),
      paste0("--n_gwas=", n_gwas),
      paste0("--chrom=", chr),
      paste0("--seed=", seed),
      paste0("--out_dir=", shQuote(out_prefix))
    )
    message("Running PRS-CS: ", protein, " chr", chr)
    status <- system(paste(cmd, ">", shQuote(log_file), "2>&1"))
    if(status != 0L){
      stop("PRS-CS failed for ", protein, " chr", chr, ". See:\n", log_file)
    }
    
    files <- list.files(out_dir, pattern = paste0("^", protein, "_chr", chr, "_pst_eff_.*_chr", chr, "\\.txt$"), full.names = TRUE)
    if(length(files) != 1L){
      stop("Could not uniquely identify PRS-CS output for ", protein, " chr", chr, ". Found ", length(files), " candidate files.")
    }
    result_files[ii] <- files
  }
  prs_list <- lapply(
    result_files,
    function(f){ x <- fread(f, header = FALSE)
      if(ncol(x) != 6L){
        stop("Unexpected PRS-CS output format in ", f)
      }
      setnames(x, c("CHR", "SNP", "BP", "A1", "A2", "BETA"))
      x
    }
  )
  res <- rbindlist(prs_list)
  
  list(protein = protein, method = "PRS-CS", SNP = res$SNP, beta = res$BETA, raw = res, n_gwas = n_gwas, output_files = result_files, sumstats_file = sst_file)
}

############################################################
# PRS-CS real-data fit over a fixed phi grid
#
# The returned object contains one beta vector per phi so that
# comparison_results_analyze.R can select best_test_phi_oracle.
############################################################

fit_prscs_real_parallel <- function(protein, base_dir = BASE, canonical_dir = BASE2, results_dir = canonical_dir, seed = 1L, chromosomes = 1:22, phi_grid = c(1e-6, 1e-4, 1e-2, 1), n_parallel = 22L, prscs_path = "/home/user/PRScs/PRScs.py", python = "/home/user/.conda/envs/prscs/bin/python"){

  chromosomes <- as.integer(chromosomes)
  phi_grid <- unique(as.numeric(phi_grid))
  if(length(chromosomes) == 0L || anyNA(chromosomes) || any(chromosomes < 1L | chromosomes > 22L)){
    stop("chromosomes must contain integers from 1 through 22.")
  }
  if(length(phi_grid) == 0L || anyNA(phi_grid) || any(!is.finite(phi_grid)) || any(phi_grid <= 0)){
    stop("phi_grid must contain unique, finite, positive values.")
  }
  ## Read canonical GWAS summary statistics
  ss <- read_canonical(protein = protein, base_dir = canonical_dir)
  required_ss <- c("SNP", "A1", "A2", "BETA", "SE", "N")
  missing_ss <- setdiff(required_ss, names(ss))
  
  if(length(missing_ss) > 0L){
    stop("Canonical summary statistics are missing: ", paste(missing_ss, collapse = ", "))
  }
  ## Check PRS-CS installation and reference files
  if(!file.exists(prscs_path)){
    stop("PRScs.py not found: ", prscs_path)
  }
  if(!file.exists(python)){
    stop("PRS-CS Python not found: ", python)
  }
  
  ref_dir <- file.path(base_dir, "ldblk_ukbb_eur", "ldblk_ukbb_eur")
  if(!dir.exists(ref_dir)){
    stop("PRS-CS UKB EUR reference not found: ", ref_dir)
  }
  
  bim_prefix <- file.path(base_dir, "train_hm3")
  if(!file.exists(paste0(bim_prefix, ".bim"))){
    stop("BIM file not found: ", paste0(bim_prefix, ".bim"))
  }
  ## Output directory and PRS-CS input file
  out_dir <- file.path(results_dir, "prscs", "results", protein)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if(!dir.exists(out_dir)){
    stop("Could not create PRS-CS output directory: ", out_dir)
  }
  
  sst_file <- file.path(out_dir, paste0(protein, "_prscs.tsv"))
  fwrite(ss[, .(SNP, A1, A2, BETA, SE)], sst_file, sep = "\t")
  n_gwas <- as.integer(round(median(ss$N, na.rm = TRUE)))
  if(length(n_gwas) != 1L || !is.finite(n_gwas) || n_gwas <= 0L){
    stop("Could not derive a valid PRS-CS n_gwas from the canonical file.")
  }
  message(protein, ": PRS-CS n_gwas = ", n_gwas)
  
  ## Labels are used only in filenames. The numeric phi values are
  ## retained separately in grid_param and passed unchanged to PRS-CS.
  phi_label <- function(phi){
    gsub("\\+", "", format(phi, scientific = TRUE, trim = TRUE))
  }
  tasks <- CJ(phi_index = seq_along(phi_grid), chr = chromosomes, sorted = FALSE)
  tasks[, phi := phi_grid[phi_index]]
  tasks[, phi_label := vapply(phi, phi_label, character(1L))]
  n_parallel <- min(as.integer(n_parallel), nrow(tasks))
  if(!is.finite(n_parallel) || n_parallel < 1L){
    stop("n_parallel must be at least 1.")
  }
  
  message(
    "Running ", nrow(tasks), " PRS-CS jobs(",
    length(phi_grid), " phi values x ", length(chromosomes),
    " chromosomes) with up to ", n_parallel,
    " simultaneous processes."
  )
  
  ## Fit every phi-by-chromosome combination
  run_one_task <- function(i){
    task <- tasks[i]
    out_prefix <- file.path(out_dir, paste0(protein, "_phi", task$phi_label, "_chr", task$chr))
    log_file <- paste0(out_prefix, ".log")
    args <- c(
      prscs_path,
      paste0("--ref_dir=", ref_dir),
      paste0("--bim_prefix=", bim_prefix),
      paste0("--sst_file=", sst_file),
      paste0("--n_gwas=", n_gwas),
      paste0("--chrom=", task$chr),
      paste0("--phi=", format(task$phi, scientific = TRUE, trim = TRUE)),
      paste0("--seed=", seed),
      paste0("--out_dir=", out_prefix)
    )
    t0 <- Sys.time()
    status <- system2(command = python, args = args, stdout = log_file, stderr = log_file)
    list(phi_index = task$phi_index, phi = task$phi, phi_label = task$phi_label, chr = task$chr, status = as.integer(status), elapsed_min = as.numeric(difftime(Sys.time(), t0, units = "mins")), log_file = log_file, out_prefix = out_prefix)
  }
  
  task_runs <- parallel::mclapply(seq_len(nrow(tasks)), run_one_task, mc.cores = n_parallel, mc.preschedule = FALSE)
  status_vec <- vapply(task_runs, function(x) x$status, integer(1L))
  if(any(status_vec != 0L)){
    failed <- task_runs[status_vec != 0L]
    failed_description <- vapply(failed, function(x){ paste0("phi=", x$phi, ", chr=", x$chr, ", log=", x$log_file) }, character(1L))
    stop("PRS-CS failed for ", protein, " on:\n", paste(failed_description, collapse = "\n"))
  }
  
  ## Locate and read all posterior-effect files
  locate_result <- function(x){
    pattern <- paste0("^", basename(x$out_prefix), "_pst_eff_.*_chr", x$chr, "\\.txt$")
    files <- list.files(dirname(x$out_prefix), pattern = pattern, full.names = TRUE)
    if(length(files) != 1L){
      stop("Could not uniquely identify PRS-CS output for ", protein, ", phi=", x$phi, ", chr=", x$chr, ". Found ", length(files), " files.")
    }
    files[[1L]]
  }
  result_files <- vapply(task_runs, locate_result, character(1L))
  
  prs_list <- lapply(
    seq_along(result_files),
    function(i){
      x <- fread(result_files[[i]], header = FALSE)
      if(ncol(x) != 6L){
        stop("Unexpected PRS-CS output format in:\n", result_files[[i]])
      }
      setnames(x, c("CHR", "SNP", "BP", "A1", "A2", "BETA"))
      x[, phi_index := task_runs[[i]]$phi_index]
      x[, phi := task_runs[[i]]$phi]
      x
    }
  )
  raw <- rbindlist(prs_list, use.names = TRUE)
  
  ## Construct one common SNP-by-phi matrix. Inner joins make the SNP
  ## set identical across candidate models, which the scorer requires.
  key_cols <- c("CHR", "SNP", "BP", "A1", "A2")
  beta_tables <- lapply(
    seq_along(phi_grid),
    function(k){
      z <- raw[phi_index == k, c(key_cols, "BETA"), with = FALSE]
      setnames(z, "BETA", paste0("beta_", k))
      unique(z, by = key_cols)
    }
  )

  beta_wide <- Reduce(function(x, y) merge(x, y, by = key_cols, all = FALSE, sort = FALSE), beta_tables)
  beta_cols <- paste0("beta_", seq_along(phi_grid))
  beta_grid <- as.matrix(beta_wide[, ..beta_cols])
  
  storage.mode(beta_grid) <- "double"
  colnames(beta_grid) <- paste0("phi=", format(phi_grid, scientific = TRUE))
  grid_param <- data.table(model = seq_along(phi_grid), phi = phi_grid, phi_label = vapply(phi_grid, phi_label, character(1L)))
  runtime <- rbindlist(lapply(task_runs, function(x){ data.table(phi = x$phi, chromosome = x$chr, minutes = x$elapsed_min, log_file = x$log_file) }))
  message(protein, ": PRS-CS phi grid finished. Slowest task = ", round(max(runtime$minutes), 1), " min; common scored SNPs = ", nrow(beta_wide), ".")
  
  list(protein = protein, method = "PRS-CS", SNP = beta_wide$SNP, beta_grid = beta_grid, grid_param = grid_param, matched = beta_wide[, .(a1 = A1, a0 = A2)], raw = raw, n_gwas = n_gwas, runtime = runtime, output_files = result_files, sumstats_file = sst_file, phi_grid = phi_grid, seed = seed)
}

##############
# VIPRS
##############

fit_viprs_real <- function(protein, base_dir = BASE, canonical_dir = BASE2, max_iter = 1000L, threads = 8L, seed = 1L){

  ss <- read_canonical(protein = protein, base_dir = canonical_dir)
  viprs_bin <- paste0("/home/user/.conda/envs/", "viprs_conda_env/bin/viprs_fit")
  if(!file.exists(viprs_bin)){
    stop("viprs_fit executable not found:\n", viprs_bin)
  }
  ld_dir <- file.path(base_dir, "viprs", "ld")
  if(!dir.exists(ld_dir)){
    stop("VIPRS LD directory not found:\n", ld_dir)
  }
  
  out_dir <- file.path(canonical_dir, "viprs", "results", protein)
  tmp_dir <- file.path(base_dir, "viprs", "tmp_fit", protein)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  sumstats_file <- file.path(out_dir, paste0(protein, "_viprs.tsv"))
  fwrite(ss[, .(SNP, CHR, BP, A1, A2, BETA, SE, P, N)], sumstats_file, sep = "\t")
  
  mapper <- paste(
    "rsid=SNP",
    "chromosome=CHR",
    "position=BP",
    "eff_allele=A1",
    "non_eff_allele=A2",
    "beta=BETA",
    "se=SE",
    "p_value=P",
    "n=N",
    sep = ","
  )
  ## mgp_compute_ld created chromosome-level LD stores
  ## VIPRS accepts ld/chr_*
  
  ld_pattern <- file.path(ld_dir, "chr_*")
  cmd <- paste(
    shQuote(viprs_bin),
    "--ld-panel", shQuote(ld_pattern),
    "--sumstats", shQuote(sumstats_file),
    "--sumstats-format custom",
    "--custom-sumstats-mapper", shQuote(mapper),
    "--output-dir", shQuote(out_dir),
    "--output-file-prefix", shQuote(protein),
    "--temp-dir", shQuote(tmp_dir),
    "--model VIPRS",
    "--max-iter", max_iter,
    "--threads", threads,
    "--seed", seed
  )
  
  log_file <- file.path(out_dir, paste0(protein, "_viprs.log"))
  message("Running VIPRS for ", protein, "...")
  status <- system(paste(cmd, ">", shQuote(log_file), "2>&1"))
  if(status != 0L){
    stop("VIPRS failed for ", protein, ". See:\n", log_file)
  }
  
  list(protein = protein, method = "VIPRS", output_dir = out_dir, sumstats_file = sumstats_file, log_file = log_file)
}
