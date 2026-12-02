##############################
# SFBM for ldpred2/lassosum2
##############################

library(Matrix)
library(bigsnpr)
library(bigsparser)

BASE <- "/path/to/project/Protein_PRS/methods/genotype_data"

## European HM3 LD reference downloaded from Figshare
ref_dir <- file.path(
  BASE,
  "ldpred2_lassosum2",
  "reference",
  "ldref"
)

## Use the map bundled with the exact LD matrices
map_ref <- readRDS(
  file.path(ref_dir, "map.rds")
)

cat("Reference SNPs:", nrow(map_ref), "\n")

stopifnot(nrow(map_ref) == 1054330L)

## Output combined SFBM
out_prefix <- file.path(
  BASE,
  "ldpred2_lassosum2",
  "ukbb_eur_hm3_corr"
)

out_map <- file.path(
  BASE,
  "ldpred2_lassosum2",
  "ukbb_eur_hm3_map.rds"
)

## Remove only an old/incomplete conversion, if present
unlink(paste0(out_prefix, ".sbk"), force = TRUE)
unlink(paste0(out_prefix, ".rds"), force = TRUE)

corr <- NULL
n_total <- 0L

for (chr in 1:22) {
  
  ld_file <- file.path(
    ref_dir,
    paste0("LD_with_blocks_chr", chr, ".rds")
  )
  
  if (!file.exists(ld_file)) {
    stop("Missing LD file for chromosome ", chr, ": ", ld_file)
  }
  
  message("Loading chromosome ", chr, "...")
  
  Rchr <- readRDS(ld_file)
  
  ## The map and matrix must agree exactly chromosome-by-chromosome
  ind_chr <- which(map_ref$chr == chr)
  n_chr <- length(ind_chr)
  
  if (nrow(Rchr) != n_chr || ncol(Rchr) != n_chr) {
    stop(
      "CHR ", chr,
      ": LD dimension = ", nrow(Rchr), " x ", ncol(Rchr),
      ", but map contains ", n_chr, " SNPs."
    )
  }
  
  message(
    "  SNPs: ", n_chr,
    " | cumulative before: ", n_total
  )
  
  ## Build one genome-wide block-diagonal SFBM.
  ##
  ## CHR1 initializes the SFBM.
  ## Later chromosomes are added as new columns with row indices
  ## offset by the number of SNPs already present.
  if (is.null(corr)) {
    
    corr <- as_SFBM(
      Rchr,
      backingfile = out_prefix,
      compact = TRUE
    )
    
  } else {
    
    corr$add_columns(
      Rchr,
      offset_i = n_total
    )
  }
  
  n_total <- n_total + n_chr
  
  rm(Rchr)
  gc()
}

## Save the SFBM descriptor
corr$save()

## Save the matching map in exactly the same genome-wide order
saveRDS(
  map_ref,
  out_map
)

## Final consistency checks
cat("\nFinal SFBM dimensions:\n")
cat("  rows:", corr$nrow, "\n")
cat("  cols:", corr$ncol, "\n")
cat("  map :", nrow(map_ref), "\n")

stopifnot(
  corr$nrow == nrow(map_ref),
  corr$ncol == nrow(map_ref),
  n_total == nrow(map_ref)
)

cat("\nConversion completed successfully.\n")
cat("SFBM:", paste0(out_prefix, ".rds"), "\n")
cat("Backing file:", paste0(out_prefix, ".sbk"), "\n")
cat("Map:", out_map, "\n")