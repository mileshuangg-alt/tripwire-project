#!/bin/bash
#SBATCH --job-name=d036-c0cell-timing
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/scratch/user/mhuang8/tripwire_staging/d036_cell_timing_20261207/slurm-%j.out
# One-off batch timing of one D036 arm-4 (C0 + qHTS) cell; the 30-minute value is a wall-time cap,
# not an estimate. Same resources as the production cell topology. Not a standing permission to train.
set -euo pipefail
export PYTHONNOUSERSITE=1
D=/scratch/user/mhuang8/tripwire_staging/d036_cell_timing_20261207
echo "host=$(hostname) job=${SLURM_JOB_ID} start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
/scratch/user/mhuang8/envs/tripwire_cyp002/bin/python -I "${D}/package/timing_cell.py" --package "${D}/package" \
  --inputs-root /scratch/user/mhuang8/d012_runtime_qualification_20261110/tripwire-project --out "${D}/out"
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
