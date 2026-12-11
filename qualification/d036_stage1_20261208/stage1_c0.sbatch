#!/bin/bash
#SBATCH --job-name=d036-s1-c0
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:15:00
#SBATCH --array=0-2
#SBATCH --no-requeue
#SBATCH --output=/scratch/user/mhuang8/tripwire_staging/d036_stage1_20261208/slurm-c0-%A_%a.out
# D036 stage 1 (c0 architecture), one array task per seed id (GO 2026-12-08). The 15-minute value is the
# approved wall-time cap. A failed task is resubmitted into a new output directory; nothing resumes.
set -euo pipefail
export PYTHONNOUSERSITE=1
SEEDS=(20261101 20261102 20261103)
SEED=${SEEDS[$SLURM_ARRAY_TASK_ID]}
D=/scratch/user/mhuang8/tripwire_staging/d036_stage1_20261208
echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} arm=c0 seed=${SEED} start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
/scratch/user/mhuang8/envs/tripwire_cyp002/bin/python -I "${D}/package/stage1_production.py" --package "${D}/package" \
  --arm c0 --seed "${SEED}" --out "${D}/out/c0_s${SEED}"
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
