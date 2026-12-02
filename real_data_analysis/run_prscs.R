library(data.table)
library(parallel)

args <- commandArgs(trailingOnly = TRUE)

task_id <- as.integer(args[1])

new_proteins <- c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4")
proteins <- c(new_proteins)

if (
  length(task_id) != 1L ||
  is.na(task_id) ||
  task_id < 1L ||
  task_id > length(proteins)
) {
  stop(
    "Array task ID must be between 1 and ",
    length(proteins),
    "."
  )
}

protein <- proteins[task_id]

LAB_BASE <- "/path/to/project/Protein_PRS/methods/genotype_data"
LOCAL_BASE <- "/path/to/work/protein_temp"
source("/path/to/work/protein_temp/comparison_methods.R")

# The original four canonical files remain under /proj. The three
# additions have their canonical files under the local work directory.
canonical_dir <- LOCAL_BASE

cat("Starting PRS-CS for", protein, "at", as.character(Sys.time()), "\n")
ncores <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
)

if (is.na(ncores) || ncores < 1L) {
  ncores <- 1L
}

cat(
  "Canonical input root:", canonical_dir, "\n",
  "Reference/BIM root:", LAB_BASE, "\n",
  "Results root:", LOCAL_BASE, "\n"
)

obj <- fit_prscs_real_parallel(
  protein = protein,
  base_dir = LAB_BASE,
  canonical_dir = canonical_dir,
  results_dir = LOCAL_BASE,
  n_parallel = ncores,
  phi_grid = c(1e-6, 1e-4, 1e-2, 1)
)

out_dir <- file.path(LOCAL_BASE, "prscs", "results", protein)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(obj, file.path(out_dir, paste0(protein, "_prscs_fit_covadj.rds")))
cat("Finished PRS-CS for", protein, "at", as.character(Sys.time()), "\n")
