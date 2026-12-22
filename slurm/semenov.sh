#!/bin/bash
# slurm/semenov.sh
#SBATCH --job-name=semenov
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

srun python3 scripts/semenov/run_all.py