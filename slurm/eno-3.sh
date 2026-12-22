#!/bin/bash
# slurm/eno.sh
#SBATCH --job-name=eno3
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

srun --mpi=none python3 scripts/eno/run_all.py