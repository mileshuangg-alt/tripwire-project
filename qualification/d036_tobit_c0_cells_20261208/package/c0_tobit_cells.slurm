#!/bin/bash
#SBATCH --job-name=d036-c0tobit-cells
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --array=0-149
#SBATCH --no-requeue
#SBATCH --output=c0_d036_tobit_cell_%A_%a.out
#SBATCH --error=c0_d036_tobit_cell_%A_%a.err
# D036 censored-regression (Tobit) C0 arm: one cell per array task; each cell uses the Tobit stage-1 encoder of its own seed.
# The 30-minute value is the approved wall-time cap. A cell that fails leaves INCOMPLETE.json and needs
# human adjudication, never a blind retry. Resources equal the recorded D007 cell_array topology.
set -euo pipefail
PKG=/scratch/user/mhuang8/tripwire_staging/c0_d036_tobit_package_20261208
RUN_ROOT=/scratch/user/mhuang8/tripwire_staging/c0_d036_tobit_cells_run
PR=/scratch/user/mhuang8/d012_runtime_qualification_20261110/tripwire-project
T121_ENV=/scratch/user/mhuang8/envs/tripwire_cyp002
EXECUTOR_SHA=625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b

SCRATCH_RUNTIME="/scratch/user/mhuang8/actfound/runtime/c0d036tobitcell_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "${SCRATCH_RUNTIME}"/{tmp,xdg_cache,torch,cuda_cache}
export TMPDIR="${SCRATCH_RUNTIME}/tmp" XDG_CACHE_HOME="${SCRATCH_RUNTIME}/xdg_cache"
export TORCH_HOME="${SCRATCH_RUNTIME}/torch" CUDA_CACHE_PATH="${SCRATCH_RUNTIME}/cuda_cache"
export PYTHONNOUSERSITE=1

(cd "${PKG}" && sha256sum -c SHA256SUMS.txt --quiet)
[ "$(sha256sum "${PKG}/executor_source/cyp007_cell_fit.py" | cut -d' ' -f1)" = "${EXECUTOR_SHA}" ] || { echo "executor hash mismatch" >&2; exit 2; }

echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
"${T121_ENV}/bin/python" -I "${PKG}/cyp/scripts/c0_qhts_cell.py" \
  --run-root "${RUN_ROOT}" --trial-index 1 --cell-index "${SLURM_ARRAY_TASK_ID}" \
  --dataset "${PR}/cyp/data/cyp-challenge-TRAIN_inhibition.csv" \
  --original-split "${PR}/cyp/artifacts/cyp_baseline/molecule_split_assignments.csv" \
  --split-manifest-root "${PR}/cyp/artifacts/cyp_007/split_manifests" \
  --executor-source-dir "${PKG}/executor_source" --encoders "${PKG}/encoders.json" --authorize-training
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
