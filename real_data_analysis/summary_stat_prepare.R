####################################
# Prepare summary statistics files 
# for running comparison methods
####################################

library(bigsnpr)
library(data.table)
library(dplyr)

write_protein_pheno <- function(train_data, y_train, protein,
                                out_dir = "/path/to/work/protein_temp/summary_stats/pheno"){
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(nrow(train_data) == length(y_train))
  dat <- data.frame(FID   = train_data$V1, IID   = train_data$V2, PHENO = y_train)
  
  # PLINK can handle missing phenotypes, but keeping only observed
  # values makes the effective N explicit.
  dat <- dat[!is.na(dat$PHENO), ]
  outfile <- file.path(out_dir, paste0(protein, ".pheno_covadj.tsv"))
  
  data.table::fwrite(dat, outfile, sep = "\t", quote = FALSE, na = "NA")
  message(protein, ": ", nrow(dat), " observed training subjects")
  invisible(outfile)
}

#load training data
ukb_fam_train <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/ukb_hm3_mega_pca_prot_train.fam", quote="\"", comment.char="")
ukb_fam_test <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/ukb_hm3_mega_pca_prot_tune.fam", quote="\"", comment.char="")
prot_pheno_v1 <- get(load("/path/to/project/Protein_PRS/pre_processing/data/prot_pheno_v1.Rdata"))

prot_names <- c("gdf15", "il6r", "pcsk9", "shbg","angptl3", "apoe", "ccl4")
prot_names2 <- c("GDF15", "IL6R", "PCSK9", "SHBG","ANGPTL3", "APOE", "CCL4")

for(i in 1:length(prot_names)){
  y <- prot_pheno_v1[,c(2,which(colnames(prot_pheno_v1) == paste0("olink_instance_0.", prot_names[i])))]
  y <- cbind(prot_pheno_v1[,c(2,which(colnames(prot_pheno_v1) == paste0("olink_instance_0.", prot_names[i])))], 
             prot_pheno_v1[,c("age","sex","pc1","pc2","pc3","pc4","pc5","pc6","pc7","pc8","pc9","pc10","Batch")])
  covar_names <- c("age","sex",paste0("pc", 1:10), "Batch")
  
  y_train <- inner_join(ukb_fam_train[,c(1,2)], y, by = c("V1" = "IID"))[,-c(2)]
  y_test <- inner_join(ukb_fam_test[,c(1,2)], y, by = c("V1" = "IID"))[,-c(2)]
  train_complete <- complete.cases(y_train[, c(paste0("olink_instance_0.", prot_names[i]), covar_names)])
  test_complete <- complete.cases(y_test[, c(paste0("olink_instance_0.", prot_names[i]), covar_names)])
  
  cov_formula <- reformulate(termlabels = covar_names, response = paste0("olink_instance_0.", prot_names[i]))
  cov_fit <- lm(cov_formula, data = y_train[train_complete, , drop = FALSE])
  
  y_train$y <- rep(NA_real_, nrow(y_train))
  y_train[train_complete, "y"] <- residuals(cov_fit)
  y_test$y <- rep(NA_real_, nrow(y_test))
  y_test[test_complete, "y"] <- y_test[test_complete, paste0("olink_instance_0.", prot_names[i])] - predict(cov_fit, newdata = y_test[test_complete, , drop = FALSE])
  
  y_train <- y_train$y
  y_test <- y_test$y
  
  y_train_vec <- if(is.data.frame(y_train)){
    as.numeric(y_train[[1L]])
  }else if(is.matrix(y_train)){
    as.numeric(y_train[, 1L])
  }else{
    as.numeric(y_train)
  }
  
  y_test_vec <- if(is.data.frame(y_test)){
    as.numeric(y_test[[1L]])
  }else if(is.matrix(y_test)){
    as.numeric(y_test[, 1L])
  }else{
    as.numeric(y_test)
  }
  write_protein_pheno(ukb_fam_train, y_train_vec, prot_names2[i])
}


### Next, run run_gwas.sh before the following: ###
make_canonical_sumstats <- function(protein,
                                    base_dir = "/path/to/work/protein_temp"){#/path/to/project/Protein_PRS/methods/genotype_data"){
  
  gwas_dir <- file.path(base_dir, "summary_stats", "plink2")
  out_dir  <- file.path(base_dir, "summary_stats", "canonical")
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  files <- list.files(gwas_dir,  pattern = paste0("^", protein, ".*glm\\.linear$"), full.names = TRUE)
  if (length(files) != 1L){
    stop("Expected exactly one PLINK2 linear GWAS file for ", protein, "; found ", length(files))
  }
  
  x <- fread(files)
  
  # PLINK2 writes #CHROM rather than CHR.
  setnames(x, "#CHROM", "CHR")
  
  # Keep additive SNP effect only.
  if ("TEST" %in% names(x)){
    x <- x[TEST == "ADD"]
  }
  
  # Determine non-effect allele from the biallelic REF/ALT pair.
  x[, A2 := fifelse(A1 == ALT, REF, fifelse(A1 == REF, ALT, NA_character_))]
  
  canonical <- x[, .(
    SNP  = ID,
    CHR  = CHR,
    BP   = POS,
    A1   = A1,
    A2   = A2,
    BETA = BETA,
    SE   = SE,
    P    = P,
    N    = OBS_CT
  )]
  
  canonical <- canonical[
    !is.na(SNP) &
      !is.na(A1) &
      !is.na(A2) &
      is.finite(BETA) &
      is.finite(SE) &
      SE > 0
  ]
  
  canonical[, Z := BETA / SE]
  
  outfile <- file.path(
    out_dir,
    paste0(protein, "_hm3_canonical_covadj.tsv")
  )
  
  fwrite(canonical, outfile, sep = "\t")
  
  message(
    protein, ": ",
    format(nrow(canonical), big.mark = ","),
    " variants written to ", outfile
  )
  
  invisible(canonical)
}

make_canonical_sumstats("GDF15")
make_canonical_sumstats("IL6R")
make_canonical_sumstats("PCSK9")
make_canonical_sumstats("SHBG")
make_canonical_sumstats("ANGPTL3")
make_canonical_sumstats("APOE")
make_canonical_sumstats("CCL4")


