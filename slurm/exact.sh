#!/bin/bash
# slurm/exact.sh
#SBATCH --job-name=exact
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

srun python3 scripts/exact/plot_exact.py "$@"