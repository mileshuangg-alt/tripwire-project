#!/bin/sh
# D057 stage 1 (CPU, local, no Slurm): supplement tests, v2 dev build, race, threshold, winners v2 freeze.
# Run from the repo root:  sh cyp/scripts/pgp_v2_stage1.sh 2>&1 | tee analysis/cyp_015_pgp_v2_stage1.log
# Stops at the first failing step (set -e). Stops, with nothing frozen, if the fine-tune trigger fires, the
# threshold status is not ok (recall below 0.20 or target unreachable), or any fold-support/hash/reference check fails.
# The sealed test table is never loaded here (build copies it byte for byte; no model step reads it).
set -eu
RUN="uv run --frozen python -I"
CFG=cyp/artifacts/d056_pgp/pgp_config_v1.json
CFG_SHA=62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1
SUPP=$HOME/Downloads/pgp_substrate_negatives.csv
SUPP_SHA=c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c
BASE=analysis/cyp_015_pgp_split_20261211
V2=analysis/cyp_015_pgp_v2_split_20261211
RACE=analysis/cyp_015_pgp_v2_race_20261211
THR=analysis/cyp_015_pgp_v2_threshold_20261211
POOL=cyp/data/cyp-challenge-TRAIN_inhibition.csv
sum_of() { awk -v f="$2" '$2==f{print $1}' "$1/SHA256SUMS"; }

echo "== tests"
sh scripts/run_tests.sh cyp/tests/test_pgp_supp.py

echo "== build v2 development data"
$RUN cyp/scripts/pgp_supp.py build --config $CFG --supplement "$SUPP" --supplement-sha256 $SUPP_SHA \
  --base-split-dir $BASE --base-structures-dev-sha256 "$(sum_of $BASE structures_dev.csv)" \
  --base-folds-sha256 "$(sum_of $BASE dev_fold_assignments.csv)" \
  --base-structures-test-sha256 "$(sum_of $BASE structures_test.csv)" \
  --base-compounds-sha256 "$(sum_of $BASE compounds.csv)" --pool-csv $POOL --out-dir $V2

echo "== race (75 members, 4 arms; one LightGBM thread, one torch thread)"
$RUN cyp/scripts/pgp_run.py race --config $CFG --config-sha256 $CFG_SHA --pgp-split-dir $V2 \
  --structures-dev-sha256 "$(sum_of $V2 structures_dev.csv)" --folds-sha256 "$(sum_of $V2 dev_fold_assignments.csv)" \
  --split-manifest-root cyp/artifacts/cyp_007/split_manifests --run-root "$HOME/tripwire_models/run_root" \
  --trial-index 121 --dataset $POOL \
  --dataset-sha256 b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278 \
  --original-split cyp/artifacts/cyp_baseline/molecule_split_assignments.csv \
  --original-split-sha256 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902 \
  --reference-dir t121_valinf_full_20261118/full_cells_000_149 \
  --executor-source-dir qualification/t121_executor_source_20261117 \
  --executor-source-sha256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b \
  --cells 0-149 --reference-tolerance 1e-5 --batch-size 256 --lgbm-threads 1 --torch-threads 1 \
  --accelerator cpu --authorize-inference --out-dir $RACE

WIN=$($RUN -c "import json;print(json.load(open('$RACE/pgp_race_summary.json'))['selection']['label'])")
echo "== race winner: $WIN"

echo "== threshold (arm $WIN)"
$RUN cyp/scripts/pgp_run.py threshold --config $CFG --config-sha256 $CFG_SHA \
  --val-predictions $RACE/pgp_race_val_predictions.csv \
  --val-predictions-sha256 "$(shasum -a 256 $RACE/pgp_race_val_predictions.csv | awk '{print $1}')" \
  --arm-label "$WIN" --out-dir $THR

echo "== freeze pgp_winners_v2.json"
$RUN cyp/scripts/pgp_supp.py freeze --config $CFG --config-sha256 $CFG_SHA --race-dir $RACE \
  --race-summary-sha256 "$(shasum -a 256 $RACE/pgp_race_summary.json | awk '{print $1}')" \
  --threshold-report $THR/pgp_threshold_report.json \
  --threshold-report-sha256 "$(shasum -a 256 $THR/pgp_threshold_report.json | awk '{print $1}')" \
  --supplement-report $V2/supplement_report.json \
  --supplement-report-sha256 "$(shasum -a 256 $V2/supplement_report.json | awk '{print $1}')" \
  --supplement "$SUPP" --pgp-split-dir $V2 --out-json cyp/artifacts/d056_pgp/pgp_winners_v2.json

echo "== hashes for the read-back"
shasum -a 256 $V2/* $RACE/* $THR/* cyp/artifacts/d056_pgp/pgp_winners_v2.json
echo "STAGE 1 DONE: stop here; the read-back of pgp_winners_v2.json comes before stage 2."
