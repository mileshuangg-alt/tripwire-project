#!/bin/bash
#SBATCH --job-name=d036-tobit-s1-t121
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --array=0-2
#SBATCH --no-requeue
#SBATCH --output=/scratch/user/mhuang8/tripwire_staging/d036_tobit_t121_stage1_20261208/slurm-t121-%A_%a.out
# D036 censored-regression (Tobit) stage 1, updated-T121 architecture, one array task per seed id. The 20-minute value
# is the cap carried over from the BCE T121 stage 1. A failed task is resubmitted into a new output directory;
# nothing resumes.
set -euo pipefail
export PYTHONNOUSERSITE=1
SEEDS=(20261101 20261102 20261103)
SEED=${SEEDS[$SLURM_ARRAY_TASK_ID]}
D=/scratch/user/mhuang8/tripwire_staging/d036_tobit_t121_stage1_20261208
echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} arm=t121 loss=tobit seed=${SEED} start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
/scratch/user/mhuang8/envs/tripwire_cyp002/bin/python -I "${D}/package/stage1_tobit_t121_production.py" --package "${D}/package" \
  --seed "${SEED}" --out "${D}/out/t121_s${SEED}"
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
