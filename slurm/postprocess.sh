#!/bin/bash
# slurm/postprocess.sh
#SBATCH --job-name=postprocess
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --time=00:20:00
#SBATCH --output=./stdout/slurm-%j.out

python3 scripts/postprocess.py
echo "=== Готово. Сводка: results/table.csv ==="