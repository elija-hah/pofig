#!/bin/bash
# slurm/15a_p2.sh
#SBATCH --job-name=15a_p2
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

srun --mpi=none python3 scripts/15a/part2/run_all.py