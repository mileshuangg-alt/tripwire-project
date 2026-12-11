#!/bin/bash
#SBATCH --job-name=pxr005-prod
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=2:00:00
#SBATCH --no-requeue
#SBATCH --output=pxr005_%x_%j.out
#SBATCH --error=pxr005_%x_%j.err

# PXR-005 production (D037), two phases so that no test-structure prediction exists before the
# validation results have been reviewed. PXR005_PHASE is required and has no default.
#
#   PXR005_PHASE=train   (needs AUTHORIZE_PXR005_PRODUCTION=yes; RUN_ROOT must not exist)
#     1. select  : three seeds (20261210-12), D014 train -> validation, early stopping on the
#                  macro-normalized validation MAE; the only internal performance estimate.
#     2. eval    : descriptive validation metrics (per seed, seed-mean ensemble, training-mean floor).
#     3. final   : three seeds refit on all 4,139 labelled TRAIN rows for the rounded median of
#                  (best_epoch + 1) over the three select runs; no held-out score exists for these.
#     4. SHA256SUMS of every output. No TEST_BLINDED structure is read in this phase.
#
#   PXR005_PHASE=predict (needs AUTHORIZE_PXR005_PREDICT=yes; RUN_ROOT from the train phase)
#     Verifies the train-phase outputs against SHA256SUMS, then writes the ensemble-mean pEC50,
#     derived EC50 (nM) and Emax for the 513 TEST_BLINDED structures (SMILES only; no test label
#     is read) and a predict_SHA256SUMS. Submit it only after the validation results are reviewed.
#     It is short: submit with a smaller request, for example `sbatch --time=0:15:00`.
#
# Wall time (train phase): measured L40S timing (job 3560615, pxr005_timing_20261210.json) gives a
# worst case of 0.242 h per seed and 0.727 h for three seeds at 100 epochs each, 1.454 h with
# safety factor 2, inside the 2:00:00 request; early stopping normally ends select runs sooner.
# Verifies every staged file against the reviewed hash list first. Submit from the staging root,
# not from inside the extracted tree.
set -euo pipefail

: "${PXR005_PHASE:?PXR005_PHASE must be 'train' or 'predict' (no default)}"
: "${STAGE_ROOT:?STAGE_ROOT must be set explicitly (no default)}"
: "${PXR_ENV:?PXR_ENV must be set explicitly (no default)}"
: "${HASH_LIST:?HASH_LIST must point to the reviewed pxr005_stage_hashes file}"
: "${RUN_ROOT:?RUN_ROOT must be set explicitly (no default)}"

SEEDS=(20261210 20261211 20261212)
case "${PXR005_PHASE}" in
  train)
    [ "${AUTHORIZE_PXR005_PRODUCTION:-}" = "yes" ] || { echo "AUTHORIZE_PXR005_PRODUCTION=yes is required"; exit 2; }
    [ ! -e "${RUN_ROOT}" ] || { echo "RUN_ROOT already exists: ${RUN_ROOT}"; exit 2; } ;;
  predict)
    [ "${AUTHORIZE_PXR005_PREDICT:-}" = "yes" ] || { echo "AUTHORIZE_PXR005_PREDICT=yes is required"; exit 2; }
    [ -f "${RUN_ROOT}/SHA256SUMS" ] || { echo "train phase outputs missing: ${RUN_ROOT}/SHA256SUMS"; exit 2; }
    [ ! -e "${RUN_ROOT}/predictions_test513.csv" ] || { echo "predictions already exist in ${RUN_ROOT}"; exit 2; } ;;
  *) echo "PXR005_PHASE must be 'train' or 'predict'"; exit 2 ;;
esac

SCRATCH_RUNTIME="/scratch/user/mhuang8/pxr005_runtime/${SLURM_JOB_ID:-interactive}"
mkdir -p "${SCRATCH_RUNTIME}"/{tmp,xdg_cache,torch,cuda_cache} "${RUN_ROOT}"
export TMPDIR="${SCRATCH_RUNTIME}/tmp" XDG_CACHE_HOME="${SCRATCH_RUNTIME}/xdg_cache"
export TORCH_HOME="${SCRATCH_RUNTIME}/torch" CUDA_CACHE_PATH="${SCRATCH_RUNTIME}/cuda_cache"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
PY="${PXR_ENV}/bin/python"

echo "=== PXR-005 ${PXR005_PHASE} start $(date -Is) on $(hostname) job=${SLURM_JOB_ID:-none}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader || true
cd "${STAGE_ROOT}"
sha256sum -c "${HASH_LIST}"
"${PY}" -I -c "import chemprop, torch, lightning; print('chemprop', chemprop.__version__, 'torch', torch.__version__, 'lightning', lightning.__version__, 'cuda', torch.cuda.is_available())"

SELECT_DIRS=()
CKPTS=()
for s in "${SEEDS[@]}"; do
  SELECT_DIRS+=("${RUN_ROOT}/select_seed${s}")
  CKPTS+=("${RUN_ROOT}/final_seed${s}/final.ckpt")
done

if [ "${PXR005_PHASE}" = "train" ]; then
  for s in "${SEEDS[@]}"; do
    echo "=== select seed ${s} $(date -Is)"
    "${PY}" -I pxr/scripts/pxr005_train.py select --seed "${s}" --out-dir "${RUN_ROOT}/select_seed${s}" --accelerator gpu
  done
  echo "=== eval $(date -Is)"
  "${PY}" -I pxr/scripts/pxr005_eval.py --select-dirs "${SELECT_DIRS[@]}" --out-dir "${RUN_ROOT}/eval"
  for s in "${SEEDS[@]}"; do
    echo "=== final seed ${s} $(date -Is)"
    "${PY}" -I pxr/scripts/pxr005_train.py final --seed "${s}" --select-dirs "${SELECT_DIRS[@]}" --out-dir "${RUN_ROOT}/final_seed${s}" --accelerator gpu
  done
  (cd "${RUN_ROOT}" && find . -type f ! -name SHA256SUMS | sort | xargs sha256sum > SHA256SUMS)
else
  (cd "${RUN_ROOT}" && sha256sum -c SHA256SUMS)
  echo "=== predict $(date -Is)"
  "${PY}" -I pxr/scripts/pxr005_train.py predict --checkpoints "${CKPTS[@]}" --out "${RUN_ROOT}/predictions_test513.csv"
  (cd "${RUN_ROOT}" && sha256sum predictions_test513.csv > predict_SHA256SUMS)
fi
echo "=== PXR-005 ${PXR005_PHASE} end $(date -Is) exit=0"
