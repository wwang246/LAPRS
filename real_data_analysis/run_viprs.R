library(data.table)

args <- commandArgs(trailingOnly = TRUE)

task_id <- as.integer(args[1])

proteins <- c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4")
protein <- proteins[task_id]

source("/path/to/work/protein_temp/comparison_methods.R")
BASE2 = "/path/to/work/protein_temp"

cat("Starting VIPRS for", protein, "at", as.character(Sys.time()), "\n")

obj <- fit_viprs_real(protein = protein, threads = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")), max_iter = 1000L)

out_dir <- file.path(BASE2, "viprs", "results", protein)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(obj, file.path(out_dir, paste0(protein, "_viprs_fit_covadj.rds")))
cat("Finished VIPRS for", protein, "at", as.character(Sys.time()), "\n")