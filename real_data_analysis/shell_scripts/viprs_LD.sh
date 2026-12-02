#!/bin/bash

#SBATCH --job-name=estimate_viprs
#SBATCH -p general
#SBATCH --cpus-per-task=4
#SBATCH --time=47:59:59
#SBATCH --mem=64000
#SBATCH --mail-type=ALL
#SBATCH --mail-user=user@email

mkdir -p "/path/to/project/Protein_PRS/methods/genotype_data/viprs/ld"
mkdir -p "/path/to/project/Protein_PRS/methods/genotype_data/viprs/logs"
mkdir -p "/path/to/project/Protein_PRS/methods/genotype_data/viprs/tmp"

# Activate the existing VIPRS/magenpy environment
source /rhel9/apps/anaconda/2024.02/etc/profile.d/conda.sh
conda activate /home/user/.conda/envs/viprs_conda_env

mgp_compute_ld \
  --estimator windowed \
  --bfile "/path/to/project/Protein_PRS/methods/genotype_data/train_hm3" \
  --backend magenpy \
  --output-dir "/path/to/project/Protein_PRS/methods/genotype_data/viprs/ld" \
  --temp-dir "/path/to/project/Protein_PRS/methods/genotype_data/viprs/tmp" \
  --ld-window-kb 1000 \
  --genome-build GRCh37 \
  --storage-dtype int16 \
  --compressor zstd \
  --compression-level 5 \
  --metadata "Cohort=train_hm3,Ancestry=pooled,Build=GRCh37"
