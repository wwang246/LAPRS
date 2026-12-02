library(bigsnpr)

args <- commandArgs(trailingOnly = TRUE)

task_id <- as.integer(args[1])

proteins <- c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4")
protein <- proteins[task_id]

source("/path/to/work/protein_temp/comparison_methods.R")
BASE2 = "/path/to/work/protein_temp"

cat("Starting lassosum2 for", protein, "at", as.character(Sys.time()), "\n")

obj <- fit_lassosum2_real(protein = protein, ncores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))

out_dir <- file.path(BASE2, "ldpred2_lassosum2", "results",protein)
dir.create(out_dir, recursive = TRUE,showWarnings = FALSE)

saveRDS(obj, file.path(out_dir, paste0(protein, "_lassosum2_fit_covadj.rds")))
cat("Finished lassosum2 for", protein, "at", as.character(Sys.time()), "\n")