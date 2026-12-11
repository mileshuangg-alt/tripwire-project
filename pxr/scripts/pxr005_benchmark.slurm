#!/bin/bash
#SBATCH --job-name=pxr005-bench
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=1:00:00
#SBATCH --no-requeue
#SBATCH --output=pxr005_bench_%j.out
#SBATCH --error=pxr005_bench_%j.err

# PXR-005 per-unit timing (D037). Times 3 real epochs of the select stage (with validation)
# and 3 of the final stage on the target L40S, then extrapolates one seed job and the
# three-seed total against REQUESTED_WALL_HOURS (safety factor 2). It trains no model that is
# kept, saves nothing but the timing JSON, and chooses no hyperparameter.
# Deviation, recorded: this is a Slurm batch benchmark, chosen by the project owner after the
# interactive gpu-partition srun failed again (jobs 3560521 and 3560524, 2026-12-10, "Insane
# message length"), and after the local CPU attempt did not finish. It is not a precedent for
# the production jobs. The 1 h request follows the PXR-004 timing wrapper.
# The job verifies every staged file against the reviewed hash list before running.
# Submit from the staging root, not from inside the extracted tree.
set -euo pipefail

: "${STAGE_ROOT:?STAGE_ROOT must be set explicitly (no default)}"
: "${PXR_ENV:?PXR_ENV must be set explicitly (no default)}"
: "${HASH_LIST:?HASH_LIST must point to the reviewed pxr005_stage_hashes file}"
: "${OUT_JSON:?OUT_JSON must be a new output file path (no default)}"
: "${REQUESTED_WALL_HOURS:?REQUESTED_WALL_HOURS must be set explicitly (no default)}"
[ ! -e "${OUT_JSON}" ] || { echo "OUT_JSON already exists: ${OUT_JSON}"; exit 2; }

SCRATCH_RUNTIME="/scratch/user/mhuang8/pxr005_runtime/${SLURM_JOB_ID:-interactive}"
mkdir -p "${SCRATCH_RUNTIME}"/{tmp,xdg_cache,torch,cuda_cache}
export TMPDIR="${SCRATCH_RUNTIME}/tmp" XDG_CACHE_HOME="${SCRATCH_RUNTIME}/xdg_cache"
export TORCH_HOME="${SCRATCH_RUNTIME}/torch" CUDA_CACHE_PATH="${SCRATCH_RUNTIME}/cuda_cache"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1

echo "=== PXR-005 benchmark start $(date -Is) on $(hostname) job=${SLURM_JOB_ID:-none}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader || true
cd "${STAGE_ROOT}"
sha256sum -c "${HASH_LIST}"
"${PXR_ENV}/bin/python" -I -c "import chemprop, torch, lightning, pandas, scipy; print('chemprop', chemprop.__version__, 'torch', torch.__version__, 'lightning', lightning.__version__, 'pandas', pandas.__version__, 'scipy', scipy.__version__, 'cuda', torch.cuda.is_available())"
"${PXR_ENV}/bin/python" -I pxr/scripts/pxr005_benchmark.py \
  --accelerator gpu --epochs 3 --requested-wall-hours "${REQUESTED_WALL_HOURS}" \
  --safety-factor 2 --out "${OUT_JSON}"
echo "=== PXR-005 benchmark end $(date -Is) exit=0"
