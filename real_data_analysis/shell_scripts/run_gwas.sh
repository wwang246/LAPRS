#!/bin/bash

#SBATCH --job-name=protein_gwas
#SBATCH -p general
#SBATCH --cpus-per-task=8
#SBATCH --time=7:59:59
#SBATCH --mem=60000
#SBATCH --mail-type=ALL
#SBATCH --mail-user=user@email
#SBATCH --array=1-7

set -euo pipefail

module load plink/2.00

BASE=/path/to/project/Protein_PRS/methods/genotype_data
SUMSTAT=/path/to/project/Protein_PRS/methods/genotype_data/summary_stats
PHENO=/path/to/work/protein_temp/summary_stats/pheno
GWAS=/path/to/work/protein_temp/summary_stats/plink2
LOGS=/path/to/work/protein_temp/summary_stats/logs

PROTEINS=(GDF15 IL6R PCSK9 SHBG ANGPTL3 APOE CCL4)
PROTEIN=${PROTEINS[$((SLURM_ARRAY_TASK_ID-1))]}

echo "Protein: ${PROTEIN}"
echo "Started: $(date)"

plink2 \
  --bfile "/path/to/project/Protein_PRS/methods/genotype_data/train_hm3" \
  --pheno "${PHENO}/${PROTEIN}.pheno_covadj.tsv" \
  --pheno-name PHENO \
  --glm allow-no-covars \
  --threads "${SLURM_CPUS_PER_TASK}" \
  --out "${GWAS}/${PROTEIN}"

echo "Finished: $(date)"