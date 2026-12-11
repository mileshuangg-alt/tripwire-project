#!/bin/bash
#SBATCH --job-name=d036-qhts-timing
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --output=/scratch/user/mhuang8/tripwire_staging/d036_timing_20261207_v2/slurm-%j.out
# One-off batch timing for D036 stage 1 (approved 2026-12-07; interactive srun fails with
# "Insane message length"). The 1-hour value is a wall-time cap, not an estimate.
# Resources match the production cell topology. Not a standing permission to train.
set -euo pipefail
export PYTHONNOUSERSITE=1
PKG=/scratch/user/mhuang8/tripwire_staging/d036_timing_20261207_v2/package
echo "host=$(hostname) job=${SLURM_JOB_ID} start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
/scratch/user/mhuang8/envs/tripwire_cyp002/bin/python -I "${PKG}/timing.py" --package "${PKG}" \
  --out /scratch/user/mhuang8/tripwire_staging/d036_timing_20261207_v2/out
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
