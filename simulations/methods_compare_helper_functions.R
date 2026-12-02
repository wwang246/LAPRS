#####################################################
# Simulation comparison-method helper functions
#
# Implements summary-statistic preparation and
# SBayesR, PRS-CS, lassosum2, LDpred2, and VIPRS
# fitting for the LAPRS simulation studies.
#
# For Longleaf:
#   export LAPRS_PLATFORM=longleaf
#   export LAPRS_SOURCE_DIR=/path/to/LAPRS
#
# For local execution:
#   export LAPRS_PLATFORM=local
#   export LAPRS_SOURCE_DIR=/path/to/LAPRS
#
# If LAPRS_PLATFORM is unset, "auto" is used.
#####################################################

library(data.table)
library(dplyr)
library(genio)
library(bigsnpr)
library(bigstatsr)
library(hdf5r)
library(Matrix)

make_methods_config <- function(platform = Sys.getenv("LAPRS_PLATFORM", "auto")){
  if(platform == "auto"){
    host <- Sys.info()[["nodename"]]
    platform <- if(grepl("longleaf", host, ignore.case = TRUE)) "longleaf" else "local"
  }
  if(!platform %in% c("longleaf", "local")) stop("platform must be \"longleaf\" or \"local\".")
  
  if(platform == "longleaf"){
    base <- "/path/to/project/Protein_PRS/methods/summary_stat"
    list(platform = platform, work_dir = base,
         bfile_prefix = file.path(base, "make_bfiles", "simulated_data"),
         prscs_ref = file.path(base, "simulated_1kg_ref"),
         prscs_path = "/nas/longleaf/home/user/PRScs/PRScs.py",
         prscs_python = "/nas/longleaf/home/user/.conda/envs/prscs/bin/python",
         viprs_python = "/nas/longleaf/home/user/.conda/envs/viprs_conda_env/bin/python",
         sbayesr_sif = "/nas/longleaf/home/user/sbayesrc.sif",
         docker_image = NA_character_)
  }else{
    base <- "/path/to/local/Downloads"
    list(platform = platform, work_dir = base,
         bfile_prefix = file.path(base, "simulated_data"),
         prscs_ref = file.path(base, "simulated_1kg_ref"),
         prscs_path = file.path(base, "PRScs", "PRScs.py"),
         prscs_python = "/opt/homebrew/bin/python3",
         viprs_python = "/path/to/local/Library/r-miniconda-arm64/envs/viprs_conda_env/bin/python",
         sbayesr_sif = NA_character_,
         docker_image = "zhiliz/sbayesrc:0.2.6")
  }
}

make_summary_statistics <- function(X, y, snp_id, chr, bp, a1, a2, outdir = METHODS_CFG$work_dir){
  n <- nrow(X); p <- ncol(X)
  beta <- se <- z <- pval <- maf <- numeric(p)
  
  for(j in seq_len(p)){
    fit <- lm.fit(cbind(1, X[, j]), y)
    beta[j] <- fit$coefficients[2]
    sigma2 <- sum(fit$residuals^2) / (n - 2)
    ssx <- sum((X[, j] - mean(X[, j]))^2)
    se[j] <- sqrt(sigma2 / ssx)
    z[j] <- beta[j] / se[j]
    pval[j] <- 2 * pnorm(-abs(z[j]))
    maf[j] <- mean(X[, j]) / 2
  }
  
  saveRDS(crossprod(X) / n, file.path(outdir, "ld.rds"))
  list(beta = beta, se = se, z = z, p = pval, maf = maf, n = n,
       table = data.frame(SNP = snp_id, CHR = chr, BP = bp, A1 = a1, A2 = a2,
                          BETA = beta, SE = se, Z = z, P = pval, MAF = maf, N = n))
}

make_bfiles <- function(sim, G_train, y_train, prefix = METHODS_CFG$bfile_prefix){
  num_snps <- length(sim$snp_pos); num_samples <- nrow(G_train)
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  
  genotypes <- t(G_train)
  rownames(genotypes) <- paste0("rs_sim_", seq_len(num_snps))
  colnames(genotypes) <- paste0("ind_", seq_len(num_samples))
  bim <- data.frame(chr = sim$snp_chr, snp = rownames(genotypes), id = rownames(genotypes),
                    posg = 0, pos = sim$snp_pos, alt = "C", ref = "G")
  fam <- data.frame(fam = colnames(genotypes), id = colnames(genotypes), pat = 0, mat = 0,
                    sex = 0, pheno = y_train)
  
  invisible(capture.output(write_plink(file = prefix, X = genotypes, bim = bim, fam = fam), type = "message"))
  bim_check <- fread(paste0(prefix, ".bim"), header = FALSE)
  if(nrow(bim_check) != num_snps || !all(bim_check$V2 == rownames(genotypes))){
    stop("Written PLINK BIM does not match the current simulation.")
  }
  invisible(NULL)
}

fit_identifiable <- function(X_train, y_train, sim, alpha_cis, kappa){
  laprs(
    X = X_train, y = y_train, snp_chr = sim$snp_chr, snp_pos = sim$snp_pos,
    gene_chr = sim$gene_chr, gene_pos = sim$gene_pos, alpha_cis = alpha_cis, kappa = kappa
  )
}

fit_sbayesr <- function(sumstats, seed, cfg = METHODS_CFG){
  out_dir <- cfg$work_dir
  dir.create(file.path(out_dir, "sbayesr_log"), recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, "sbayesr_log", paste0("sbayesr_seed_", seed, ".log"))
  ma_file <- file.path(out_dir, "simulated_data.ma")
  
  obj <- copy(as.data.table(sumstats$table))[, .(SNP, A1, A2, freq = MAF, b = BETA, se = SE, p = P, N)]
  fwrite(obj, ma_file, sep = " ", quote = FALSE)
  
  if(cfg$platform == "longleaf"){
    bind <- paste0(out_dir, ":/data")
    cmd_ld <- paste("apptainer exec --bind", shQuote(bind), shQuote(cfg$sbayesr_sif),
                    "gctb --bfile /data/make_bfiles/simulated_data --make-sparse-ldm --out /data/simulated_data")
    cmd_fit <- paste("apptainer exec --bind", shQuote(bind), shQuote(cfg$sbayesr_sif),
                     "gctb --sbayes R --ldm /data/simulated_data.ldm.sparse",
                     "--gwas-summary /data/simulated_data.ma --pi 0.95,0.02,0.02,0.01",
                     "--gamma 0.0,0.01,0.1,1 --chain-length 10000 --burn-in 2000 --out /data/sbayesr_output")
  }else{
    mount <- paste0("-v ", shQuote(paste0(out_dir, ":/data")))
    bfile_in_container <- basename(cfg$bfile_prefix)
    cmd_ld <- paste("docker run --rm --platform linux/amd64 --entrypoint gctb", mount, cfg$docker_image,
                    "--bfile /data/", bfile_in_container, " --make-sparse-ldm --out /data/simulated_data", sep = "")
    cmd_fit <- paste("docker run --rm --platform linux/amd64 --entrypoint gctb", mount, cfg$docker_image,
                     "--sbayes R --ldm /data/simulated_data.ldm.sparse --gwas-summary /data/simulated_data.ma",
                     "--pi 0.95,0.02,0.02,0.01 --gamma 0.0,0.01,0.1,1",
                     "--chain-length 10000 --burn-in 2000 --out /data/sbayesr_output")
  }
  
  if(system(paste(cmd_ld, ">", shQuote(log_file), "2>&1")) != 0L) stop("SBayesR LD construction failed: ", log_file)
  if(system(paste(cmd_fit, ">>", shQuote(log_file), "2>&1")) != 0L) stop("SBayesR failed: ", log_file)
  fread(file.path(out_dir, "sbayesr_output.snpRes"))
}

prep_prscs <- function(sim, sumstats, cfg = METHODS_CFG){
  outdir <- cfg$work_dir; ref_dir <- cfg$prscs_ref
  dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
  
  fwrite(sumstats$table[, c("SNP", "A1", "A2", "BETA", "P")],
         file.path(outdir, "prscs_sumstats.txt"), sep = "\t")
  metadata <- sumstats$table[, c("CHR", "SNP", "BP", "A1", "A2", "MAF")]
  write.table(metadata, file.path(ref_dir, "snpinfo_1kg_hm3"), row.names = FALSE,
              col.names = TRUE, quote = FALSE, sep = " ")
  
  bounds <- data.frame(V1 = rep("blk_1", 22), V2 = rep(min(sumstats$table$BP), 22),
                       V3 = rep(max(sumstats$table$BP), 22))
  write.table(bounds, file.path(ref_dir, "ldblk_1kg_eur.txt"), row.names = FALSE,
              col.names = FALSE, quote = FALSE, sep = " ")
  
  for(chr in 1:22){
    idx <- which(sumstats$table$CHR == chr)
    if(!length(idx)) next
    h5 <- hdf5r::H5File$new(file.path(ref_dir, paste0("ldblk_1kg_chr", chr, ".hdf5")), mode = "w")
    grp <- h5$create_group("blk_1")
    grp[["ldblk"]] <- as.matrix(sim$R[idx, idx, drop = FALSE])
    grp[["snplist"]] <- as.character(sumstats$table$SNP[idx])
    h5$close_all()
  }
}

fit_prscs <- function(G_train, sumstats, seed, cfg = METHODS_CFG){
  out_dir <- cfg$work_dir
  dir.create(file.path(out_dir, "prscs_log"), recursive = TRUE, showWarnings = FALSE)
  old <- list.files(out_dir, "^fit_prscs_chr.*_pst_eff_.*\\.txt$", full.names = TRUE)
  if(length(old)) unlink(old)
  
  bim_chroms <- read.table(paste0(cfg$bfile_prefix, ".bim"), header = FALSE,
                           colClasses = c("character", rep("NULL", 5)))
  active_chr <- unique(bim_chroms$V1)
  log_file <- file.path(out_dir, "prscs_log", paste0("prscs_seed_", seed, ".log"))
  
  for(chr in active_chr){
    args <- c(cfg$prscs_path, paste0("--ref_dir=", cfg$prscs_ref),
              paste0("--bim_prefix=", cfg$bfile_prefix),
              paste0("--sst_file=", file.path(out_dir, "prscs_sumstats.txt")),
              paste0("--n_gwas=", nrow(G_train)), paste0("--chrom=", chr),
              paste0("--out_dir=", file.path(out_dir, paste0("fit_prscs_chr", chr))))
    status <- system2(cfg$prscs_python, args, stdout = log_file, stderr = log_file)
    if(status != 0L) stop("PRS-CS failed on chromosome ", chr, ": ", log_file)
  }
  
  files <- list.files(out_dir, "fit_prscs_chr.*_pst_eff_.*\\.txt$", recursive = TRUE, full.names = TRUE)
  if(!length(files)) stop("No PRS-CS weight files found.")
  master <- rbindlist(lapply(files, fread, header = FALSE))
  setnames(master, c("CHR", "SNP", "BP", "A1_effect", "A2_alt", "POST_BETA"))
  if(nrow(master) != nrow(sumstats$table)) stop("PRS-CS returned ", nrow(master),
                                                " effects; expected ", nrow(sumstats$table), ".")
  
  weights <- sumstats$table %>% select(CHR, SNP, A1, A2) %>% left_join(master, by = c("CHR", "SNP"))
  if(anyNA(weights$POST_BETA)) stop("PRS-CS is missing posterior effects after alignment.")
  weights <- weights %>% mutate(
    direction_sign = case_when(A1_effect == A1 & A2_alt == A2 ~ 1,
                               A1_effect == A2 & A2_alt == A1 ~ -1, TRUE ~ 0),
    ALIGNED_BETA = POST_BETA * direction_sign
  )
  weights
}

make_bigstats_sumstats <- function(sumstats){
  obj <- sumstats$table[, c("SNP", "CHR", "BP", "A2", "A1", "BETA", "SE", "N", "P")]
  names(obj) <- c("rsid", "chr", "pos", "a0", "a1", "beta", "beta_se", "n_eff", "p")
  obj
}

fit_lassosum2 <- function(sim, sumstats){
  obj <- make_bigstats_sumstats(sumstats)
  tmp <- tempfile()
  corr <- as_SFBM(as(sim$R, "dgCMatrix"), backingfile = tmp, compact = TRUE)
  on.exit({rm(corr); gc(); unlink(paste0(tmp, ".sbk"), force = TRUE)}, add = TRUE)
  snp_lassosum2(corr = corr, df_beta = obj, nlambda = 20,
                delta = c(1e-4, 1e-3, 1e-2, 1e-1, 1), ncores = 1)
}

fit_ldpred2 <- function(sim, sumstats){
  obj <- make_bigstats_sumstats(sumstats)
  tmp <- tempfile()
  corr <- as_SFBM(as(sim$R, "dgCMatrix"), backingfile = tmp, compact = TRUE)
  on.exit({rm(corr); gc(); unlink(paste0(tmp, ".sbk"), force = TRUE)}, add = TRUE)
  
  h2_est <- 0.7
  grid <- expand.grid(p = 10^seq(-4, 0, by = 1),
                      h2 = h2_est * c(0.7, 1, 1.4), sparse = c(FALSE, TRUE))
  snp_ldpred2_grid(corr = corr, df_beta = obj,
                   grid_param = grid, ncores = 1)
}

setup_reticulate <- function(cfg = METHODS_CFG){
  if(!requireNamespace("reticulate", quietly = TRUE)) stop("Package 'reticulate' is not installed.")
  if(reticulate::py_available(initialize = FALSE)){
    current <- normalizePath(reticulate::py_config()$python, mustWork = FALSE)
    expected <- normalizePath(cfg$viprs_python, mustWork = FALSE)
    if(current != expected) stop("reticulate already initialized with ", current, "; expected ", expected, ".")
  }else{
    reticulate::use_python(cfg$viprs_python, required = TRUE)
  }
  list(viprs = reticulate::import("viprs"), magenpy = reticulate::import("magenpy"),
       pd = reticulate::import("pandas"), config = reticulate::py_config())
}

fit_viprs <- function(sim, sumstats, G_train, G_test, cfg = METHODS_CFG){
  if(!exists("VIPRS_PY", inherits = TRUE)) assign("VIPRS_PY", setup_reticulate(cfg), envir = .GlobalEnv)
  py <- get("VIPRS_PY", envir = .GlobalEnv)
  p <- ncol(G_train)
  expected_snps <- paste0("rs_sim_", seq_len(p))
  if(ncol(G_test) != p) stop("VIPRS train/test SNP mismatch.")
  
  gwas_file <- file.path(cfg$work_dir, "gwas_summary_stats_min.txt")
  gwas <- data.frame(
    "#CHROM" = sumstats$table$CHR, POS = sumstats$table$BP, ID = sumstats$table$SNP,
    REF = sumstats$table$A2, ALT = sumstats$table$A1, A1 = sumstats$table$A1,
    FIRTH = "N", TEST = "ADD", OBS_CT = sumstats$table$N, BETA = sumstats$table$BETA,
    SE = sumstats$table$SE, T_STAT = sumstats$table$BETA / sumstats$table$SE,
    P = sumstats$table$P, check.names = FALSE
  )
  fwrite(gwas, gwas_file, sep = "\t")
  
  gdl <- py$magenpy$GWADataLoader(bed_files = cfg$bfile_prefix, sumstats_files = gwas_file,
                                  sumstats_format = "PLINK")
  if(sum(sapply(gdl$snps, length)) != p || nrow(sumstats$table) != p){
    stop("VIPRS GWADataLoader does not match current simulation.")
  }
  
  ld_dir <- file.path(cfg$work_dir, "temp_viprs")
  if(dir.exists(ld_dir)) unlink(ld_dir, recursive = TRUE, force = TRUE)
  dir.create(ld_dir, recursive = TRUE, showWarnings = FALSE)
  gdl$compute_ld(estimator = "windowed", output_dir = ld_dir, kb_window_size = 1000)
  
  model_mod <- reticulate::import("viprs.model.VIPRS")
  model <- model_mod$VIPRS(gdl = gdl)
  model$fit(max_iter = as.integer(1000))
  
  reticulate::py_assign("model_current", model)
  reticulate::py_assign("gdl_current", gdl)
  reticulate::py_run_string("
eta_current = {str(chrom): values for chrom, values in model_current.eta.items()}
snps_current = {str(chrom): values for chrom, values in gdl_current.snps.items()}
")
  main <- reticulate::import_main()
  eta <- reticulate::py_get_attr(main, "eta_current")
  snps <- reticulate::py_get_attr(main, "snps_current")
  
  eta_n <- sum(sapply(names(eta), function(chr) length(as.numeric(eta[[chr]]))))
  snp_n <- sum(sapply(names(snps), function(chr) length(snps[[chr]])))
  if(eta_n != p || snp_n != p) stop("VIPRS returned an unexpected number of SNP effects.")
  
  viprs_snps <- unlist(lapply(names(snps), function(chr) as.character(snps[[chr]])), use.names = FALSE)
  if(!setequal(viprs_snps, expected_snps)) stop("VIPRS SNP IDs do not match current simulation.")
  
  beta <- numeric(p)
  for(chr in names(snps)){
    ids <- as.character(snps[[chr]])
    idx <- match(ids, expected_snps)
    if(anyNA(idx)) stop("VIPRS returned unknown SNP IDs.")
    beta[idx] <- as.numeric(eta[[chr]])
  }
  if(anyNA(beta)) stop("NA values after aligning VIPRS effects.")
  beta
}
