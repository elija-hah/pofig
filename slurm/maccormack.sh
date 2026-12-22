#!/bin/bash
# slurm/maccormack.sh
#SBATCH --job-name=maccormack
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

srun --mpi=none python3 scripts/maccormack/run_all.py