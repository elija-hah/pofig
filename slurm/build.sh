#!/bin/bash
#SBATCH --job-name=build
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:10:00
#SBATCH --output=./stdout/slurm-%j.out

module load gcc/12        # ← конкретную версию взять из README
module load cmake/3.27    # ← если cmake не в дефолтном PATH

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

ctest --test-dir build --output-on-failure