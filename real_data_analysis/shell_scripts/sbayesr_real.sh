#!/bin/bash

#SBATCH --job-name=sbayesr
#SBATCH -p general
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mem=60000
#SBATCH --mail-type=ALL
#SBATCH --mail-user=user@email
#SBATCH --array=1-7

module purge
module load r/4.5.0
module load intel/2025.0.1
module load apptainer/1.5.0
module load gctb/2.5.5

export R_LIBS_USER=/path/to/project/R_packages/R-4.5.0-MKL

R_SCRIPT=$1

/home/user/R-4.5.0/bin/R \
--vanilla \
--args ${SLURM_ARRAY_TASK_ID} \
< "${R_SCRIPT}" \
> "${R_SCRIPT}.${SLURM_ARRAY_TASK_ID}.out" \
2> "${R_SCRIPT}.${SLURM_ARRAY_TASK_ID}.err"