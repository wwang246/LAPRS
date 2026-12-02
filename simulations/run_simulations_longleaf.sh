#!/bin/bash

#SBATCH --job-name=laprs_sim
#SBATCH -p general
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=71:59:59
#SBATCH --mem=95000
#SBATCH --mail-type=ALL
#SBATCH --mail-user=user@email

module purge
module load r/4.5.0
module load intel/2025.0.1
module load apptainer/1.5.0

export R_LIBS_USER=/path/to/project/R_packages/R-4.5.0-MKL
export LAPRS_PLATFORM=longleaf
export LAPRS_SOURCE_DIR=/path/to/LAPRS

R_SCRIPT=$1

/nas/longleaf/home/user/R-4.5.0/bin/R \
  --vanilla \
  < "${R_SCRIPT}" \
  > "${R_SCRIPT}.out" \
  2> "${R_SCRIPT}.err"