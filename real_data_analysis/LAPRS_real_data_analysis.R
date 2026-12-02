rm(list = ls())
arrayid <- as.numeric(commandArgs(TRUE)[1])

library(bigsnpr)
library(biomaRt)
library(data.table)

### Helper functions ###
source("/path/to/project/Protein_PRS/methods/main_framework/prepare_laprs_blocks.R")
source("/path/to/project/Protein_PRS/methods/main_framework/initialize_laprs_block_state.R")
source("/path/to/project/Protein_PRS/methods/main_framework/LAPRS_blockwise.R")

predict_laprs_real <- function(fit, G, ind){
  
  ind <- as.integer(ind)
  if(length(ind) == 0L) return(numeric(0))
  pred <- rep(fit$intercept, length(ind))

  # prediction block-by-block
  offset <- 0L
  
  for(bb in seq_along(fit$blocks)){
    z <- fit$blocks[[bb]]
    p_b <- length(z$x_col)
    
    jj <- seq.int(offset + 1L, offset + p_b)
    Xnew_b <- as.matrix(G[ind, z$x_col, drop = FALSE])
    
    # mean-impute using training means
    if(anyNA(Xnew_b)){
      for(j in seq_len(p_b)){
        miss <- is.na(Xnew_b[, j])
        if(any(miss)){
          Xnew_b[miss, j] <- z$x_mean[j]
        }
      }
    }
    pred <- pred + as.numeric(Xnew_b %*% fit$beta_raw[jj])
    offset <- offset + p_b
    rm(Xnew_b)
  }
  pred
}

### Protein gene and position ###

# # proteins_use <- c("GDF15", "IL6R", "PCSK9", "SHBG")
# proteins_use2 <- c("CCL4", "ANGPTL3", "APOE")
# mart37 <- biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", GRCh = 37)
# 
# get_laprs_gene_annotation <- function(gene_symbols, mart = mart37){
#   ann <- biomaRt::getBM(attributes = c("external_gene_name", "ensembl_gene_id", "chromosome_name",
#                                        "start_position", "end_position", "strand", "gene_biotype"),
#     filters = "external_gene_name", values = unique(gene_symbols), mart = mart)
#   ann <- as.data.table(ann)
# 
#   ## autosomes only, matching current HM3 setup
#   ann <- ann[chromosome_name %in% as.character(1:22)]
#   ## preferentially retain protein-coding annotation
#   ann <- ann[gene_biotype == "protein_coding"]
#   ann[, gene_chr := as.integer(chromosome_name)]
# 
#   ## TSS:
#   ## + strand -> genomic start
#   ## - strand -> genomic end
#   ann[, gene_pos := fifelse(strand == 1, start_position, end_position)]
#   setorder(ann, external_gene_name, ensembl_gene_id)
#   ann[, .(protein = external_gene_name, ensembl_gene_id, gene_chr, gene_pos, gene_start = start_position,
#           gene_end = end_position, strand)]
# }
# 
# protein_annotation <- get_laprs_gene_annotation(proteins_use2)
# saveRDS(protein_annotation, file = "/path/to/work/protein_temp/protein_annotation2.Rdata")
# protein_annotation <- readRDS("/path/to/work/protein_temp/protein_annotation2.Rdata")

# If biomaRt is not available, 

library(ensembldb)
library(EnsDb.Hsapiens.v75)
library(AnnotationFilter)
library(data.table)
library(GenomicRanges)

proteins <- c(
  "GDF15",
  "IL6R",
  "PCSK9",
  "SHBG",
  "ANGPTL3",
  "APOE",
  "CCL4"
)

edb <- EnsDb.Hsapiens.v75

gr <- ensembldb::genes(
  edb,
  filter = AnnotationFilter::GeneNameFilter(proteins),
  return.type = "GRanges"
)

ann0 <- as.data.frame(gr)

protein_annotation_new <- data.table(
  protein = ann0$gene_name,
  ensembl_gene_id = ann0$gene_id,
  gene_chr = as.integer(as.character(ann0$seqnames)),
  gene_start = as.integer(ann0$start),
  gene_end = as.integer(ann0$end),
  strand = ifelse(
    as.character(ann0$strand) == "+",
    1L,
    -1L
  )
)

protein_annotation_new[
  ,
  gene_pos := ifelse(
    strand == 1L,
    gene_start,
    gene_end
  )
]

protein_annotation_new <- protein_annotation_new[
  match(proteins, protein)
]

stopifnot(
  nrow(protein_annotation_new) == length(proteins),
  identical(protein_annotation_new$protein, proteins),
  !anyNA(protein_annotation_new$gene_chr),
  !anyNA(protein_annotation_new$gene_pos)
)

protein_annotation_new

#verify:
old_annotation <- readRDS(
  "/path/to/project/Protein_PRS/methods/main_framework/protein_annotation.Rdata"
)

check_old <- merge(
  old_annotation,
  protein_annotation_new,
  by = "protein",
  suffixes = c("_old", "_new")
)

check_old[
  ,
  .(
    protein,
    same_id =
      ensembl_gene_id_old == ensembl_gene_id_new,
    same_chr =
      gene_chr_old == gene_chr_new,
    same_start =
      gene_start_old == gene_start_new,
    same_end =
      gene_end_old == gene_end_new,
    same_strand =
      strand_old == strand_new
  )
]

saveRDS(protein_annotation_new, "/path/to/work/protein_temp/protein_annotation.Rdata")
saveRDS(protein_annotation_new[5:7,], "/path/to/work/protein_temp/protein_annotation2.Rdata")

### Prepare genotype data ###

obj.bigSNP <- snp_attach("/path/to/project/Protein_PRS/methods/genotype_data/train.rds")
G <- obj.bigSNP$genotypes
map <- obj.bigSNP$map

class(G)
dim(G)
names(map)
head(map)

variant_info <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/hm3.snplist.txt", header = TRUE, stringsAsFactors = FALSE)
colnames(variant_info)[1] <- "rsID"
ld_blocks <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/hm3_ld_blocks.txt", header = TRUE, stringsAsFactors = FALSE)

LAPRS_real_data_prep <- function(obj.bigSNP, variant_info, ld_blocks){

  ## obj.bigSNP
  map <- as.data.table(obj.bigSNP$map)
  geno_map <- map[, .(
    chr       = as.integer(chromosome),
    rsID      = as.character(marker.ID),
    pos       = as.numeric(physical.pos),
    geno_A1   = toupper(as.character(allele1)),
    geno_A2   = toupper(as.character(allele2)),
    x_col     = .I
  )]

  ## 2. External HM3 variant information
  variant_info <- as.data.table(variant_info)

  variant_info[, `:=`(
    rsID = as.character(rsID),
    A1   = toupper(as.character(A1)),
    A2   = toupper(as.character(A2))
  )]

  ## Duplicate checks
  dup_geno <- geno_map[duplicated(rsID), unique(rsID)]
  dup_info <- variant_info[duplicated(rsID), unique(rsID)]

  if(length(dup_geno) > 0){
    warning(length(dup_geno), " duplicated rsIDs in genotype map.")
  }
  if(length(dup_info) > 0){
    warning(length(dup_info), " duplicated rsIDs in variant_info.")
  }

  ## Match requested HM3 SNPs to genotype columns
  matched <- merge(variant_info, geno_map, by = "rsID", all.x = TRUE, sort = FALSE)

  ## Allele QC: Same or reversed allele order are both acceptable for selecting the genotype column.
  ## LAPRS will estimate beta directly from the coding in G.

  matched[, allele_status := fifelse(is.na(x_col), "not_in_genotype",
                                     fifelse(A1 == geno_A1 & A2 == geno_A2, "same",
                                             fifelse(A1 == geno_A2 & A2 == geno_A1, "reversed", "mismatch")))]

  ## Keep genotype-matched, allele-compatible SNPs
  hm3_map <- matched[allele_status %in% c("same", "reversed")]

  ## Prepare LD block boundaries
  blocks <- as.data.table(ld_blocks)
  blocks[, chr_num := as.integer(sub("^chr", "", as.character(chr)))]
  blocks[, `:=`(start = as.numeric(start), stop  = as.numeric(stop))]
  setorder(blocks, chr_num, start)
  blocks[, block_id := .I]

  ## Assign SNPs to [start, stop) LD blocks: Use half-open intervals because adjacent blocks share their boundary coordinates.
  hm3_map[, block_id := NA_integer_]
  for(cc in sort(unique(hm3_map$chr))){
    snp_idx <- which(hm3_map$chr == cc)
    block_idx <- which(blocks$chr_num == cc)

    if (length(snp_idx) == 0 || length(block_idx) == 0) next
    chr_blocks <- blocks[block_idx]
    pos <- hm3_map$pos[snp_idx]

    # latest block start <= SNP position
    j <- findInterval(pos, chr_blocks$start)
    valid <- j > 0

    # enforce [start, stop)
    valid[valid] <- pos[valid] < chr_blocks$stop[j[valid]]
    hm3_map$block_id[snp_idx[valid]] <- chr_blocks$block_id[j[valid]]
  }

  ## Drop variants outside defined LD blocks
  hm3_map_in_blocks <- hm3_map[!is.na(block_id)]

  ## Integer genotype-column lists only
  block_indices <- split(hm3_map_in_blocks$x_col, hm3_map_in_blocks$block_id)

  ## Block-size information
  block_sizes <- data.table(
    block_id = as.integer(names(block_indices)),
    n_snps   = lengths(block_indices)
  )

  ## QC summary
  qc <- list(n_variant_info = nrow(variant_info),
             n_matched_rsid = sum(!is.na(matched$x_col)),
             allele_status = table(matched$allele_status, useNA = "ifany"),
             n_allele_compatible = nrow(hm3_map),
             n_assigned_to_block = nrow(hm3_map_in_blocks),
             n_unassigned_to_block = sum(is.na(hm3_map$block_id)),
             n_blocks_with_snps = length(block_indices),
             block_size_summary = summary(block_sizes$n_snps),
             block_size_quantiles = quantile(block_sizes$n_snps, c(.50, .75, .90, .95, .99, 1)))

  return(list(variant_map   = hm3_map_in_blocks,
              block_indices = block_indices,
              block_sizes   = block_sizes,
              blocks        = blocks,
              qc            = qc))
}

hm3_prep <- LAPRS_real_data_prep(obj.bigSNP = obj.bigSNP, variant_info = variant_info, ld_blocks = ld_blocks)
save(hm3_prep, file = "/path/to/project/Protein_PRS/methods/main_framework/hm3_prep.Rdata")

library(dplyr)
library(bigsnpr)
obj_train <- snp_attach("/path/to/project/Protein_PRS/methods/genotype_data/train.rds")
obj_test <- snp_attach("/path/to/project/Protein_PRS/methods/genotype_data/tune.rds")
G <- G_train <- obj_train$genotypes
G_test <- obj_test$genotypes
dim(G_train)
dim(G_test)

#load training data
ukb_fam_train <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/ukb_hm3_mega_pca_prot_train.fam", quote="\"", comment.char="")
ukb_fam_test <- read.table("/path/to/project/Protein_PRS/methods/genotype_data/ukb_hm3_mega_pca_prot_tune.fam", quote="\"", comment.char="")

prot_pheno_v1 <- get(load("/path/to/project/Protein_PRS/pre_processing/data/prot_pheno_v1.Rdata"))

prot_names <- c("gdf15", "il6r", "pcsk9", "shbg","angptl3", "apoe", "ccl4") 
y <- cbind(prot_pheno_v1[,c(2,which(colnames(prot_pheno_v1) == paste0("olink_instance_0.", prot_names[arrayid])))], 
           prot_pheno_v1[,c("age","sex","pc1","pc2","pc3","pc4","pc5","pc6","pc7","pc8","pc9","pc10","Batch")])
covar_names <- c("age","sex",paste0("pc", 1:10), "Batch")

y_train <- inner_join(ukb_fam_train[,c(1,2)], y, by = c("V1" = "IID"))[,-c(2)]
y_test <- inner_join(ukb_fam_test[,c(1,2)], y, by = c("V1" = "IID"))[,-c(2)]
train_complete <- complete.cases(y_train[, c(paste0("olink_instance_0.", prot_names[arrayid]), covar_names)])
test_complete <- complete.cases(y_test[, c(paste0("olink_instance_0.", prot_names[arrayid]), covar_names)])

cov_formula <- reformulate(termlabels = covar_names, response = paste0("olink_instance_0.", prot_names[arrayid]))
cov_fit <- lm(cov_formula, data = y_train[train_complete, , drop = FALSE])

y_train$y <- rep(NA_real_, nrow(y_train))
y_train[train_complete, "y"] <- residuals(cov_fit)
y_test$y <- rep(NA_real_, nrow(y_test))
y_test[test_complete, "y"] <- y_test[test_complete, paste0("olink_instance_0.", prot_names[arrayid])] - predict(cov_fit, newdata = y_test[test_complete, , drop = FALSE])

y_train <- y_train$y
y_test <- y_test$y

y_train_vec <- if(is.data.frame(y_train)){
  as.numeric(y_train[[1L]])
} else if(is.matrix(y_train)){
  as.numeric(y_train[, 1L])
} else{
  as.numeric(y_train)
}

y_test_vec <- if(is.data.frame(y_test)){
  as.numeric(y_test[[1L]])
} else if(is.matrix(y_test)){
  as.numeric(y_test[, 1L])
} else{
  as.numeric(y_test)
}

N <- nrow(G)
train_obs_idx <- which(!is.na(y_train_vec))
train_miss_idx <- which(is.na(y_train_vec))
test_obs_idx <- which(!is.na(y_test_vec))
test_miss_idx <- which(is.na(y_test_vec))

protein_annotation <- readRDS("/path/to/work/protein_temp/protein_annotation.Rdata")
hm3_prep <- get(load("/path/to/project/Protein_PRS/methods/main_framework/hm3_prep.Rdata"))

gene_chr <- protein_annotation$gene_chr
gene_pos <- protein_annotation$gene_start

cat("arrayid =", arrayid, "\n")
cat("protein =", protein_annotation$protein[arrayid], "\n")
cat("gene_chr =", gene_chr[arrayid], "\n")
cat("gene_pos =", gene_pos[arrayid], "\n")

cat("NA chr in variant_map =", sum(is.na(hm3_prep$variant_map$chr)), "\n")
cat("NA pos in variant_map =", sum(is.na(hm3_prep$variant_map$pos)), "\n")
gene_chr_i <- gene_chr[arrayid]
gene_pos_i <- gene_pos[arrayid]

if(length(gene_chr_i) != 1L ||
   is.na(gene_chr_i) ||
   !is.finite(gene_chr_i)){
  stop("gene_chr must be one non-missing chromosome for this protein.")
}

if(length(gene_pos_i) != 1L ||
   is.na(gene_pos_i) ||
   !is.finite(gene_pos_i)){
  stop("gene_pos must be one non-missing genomic position for this protein.")
}

prep_file <- paste0("/path/to/work/protein_temp/prep_",prot_names[arrayid],"_covadj.Rdata")
if(file.exists(prep_file)){
  loaded <- load(prep_file)
  prep <- get(loaded[loaded == "prep"])
}else{
  prep <- prepare_laprs_blocks(
    G = G_train,
    y = y_train_vec,
    obs_idx = train_obs_idx,
    variant_map = hm3_prep$variant_map,
    block_indices = hm3_prep$block_indices,
    gene_chr = gene_chr[arrayid],
    gene_pos = gene_pos[arrayid],
    alpha_cis = 1.5,
    kappa = 1.5e5
  )
  save(prep, file = prep_file, compress = FALSE)
}

fit <- fit_laprs_real(
  G = G_train,
  y = y_train_vec,
  variant_map = hm3_prep$variant_map,
  block_indices = hm3_prep$block_indices,
  gene_chr = gene_chr[arrayid],
  gene_pos = gene_pos[arrayid],
  prep = prep,
  alpha_cis = 1.5,
  kappa = 1.5e5,
  rho_prior_expected = 100,
  rho_prior_weight = 1,
  obs_idx = train_obs_idx,
  geno_chunk_size = 100,
  verbose = TRUE
)
prot_name <- protein_annotation$protein[arrayid]
save(fit, file = paste0("/path/to/work/protein_temp/fit_", prot_name, "_covadj.Rdata")) #save(fit, file = paste0("/path/to/project/Protein_PRS/methods/main_framework/fit_", prot_name, ".Rdata"))
# 
# pred_test_obs <- predict_laprs_real(fit = fit, G = G_test, ind = test_obs_idx)
# test_cor <- cor(pred_test_obs, y_test[test_obs_idx])
# test_r2 <- test_cor^2
# test_rmse <- sqrt(mean((pred_test_obs - y_test[test_obs_idx])^2))
# test_mae <- mean(abs(pred_test_obs - y_test[test_obs_idx]))
# 
# results <- c(test_cor = test_cor, test_r2 = test_r2, test_rmse = test_rmse,
#              test_mae = test_mae, n_test_observed = length(test_obs_idx))
# 
# pred_train_missing <- predict_laprs_real(fit = fit, G = G_train, ind = train_miss_idx)
# pred_test_missing <- predict_laprs_real(fit = fit, G = G_test, ind = test_miss_idx)
# 
# results_all <- list(results = results,
#                     pred_train_missing = pred_train_missing,
#                     pred_test_missing = pred_test_missing)
# 
# save(results_all, file = "/path/to/project/Protein_PRS/methods/main_framework/results_all.Rdata")
