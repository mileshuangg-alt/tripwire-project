#!/bin/sh
# D057 stage 2 (CPU, local, no Slurm): run ONLY after the bookkeeper read-back of pgp_winners_v2.json.
# Run from the repo root:  sh cyp/scripts/pgp_v2_stage2.sh 2>&1 | tee analysis/cyp_015_pgp_v2_stage2.log
# Order: panel tests, the ONE sealed test scoring at the frozen v2 threshold, panel re-read at v2 without the
# drugs that entered the supplement. Do not run this script twice: the sealed scoring is single use
# (the output directory is exclusive, so a second run stops at the test step).
set -eu
RUN="uv run --frozen python -I"
CFG=cyp/artifacts/d056_pgp/pgp_config_v1.json
CFG_SHA=62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1
V2=analysis/cyp_015_pgp_v2_split_20261211
WJ=cyp/artifacts/d056_pgp/pgp_winners_v2.json
WSHA=$(shasum -a 256 $WJ | awk '{print $1}')
sum_of() { awk -v f="$2" '$2==f{print $1}' "$1/SHA256SUMS"; }
POOL=cyp/data/cyp-challenge-TRAIN_inhibition.csv
MODEL="--config $CFG --config-sha256 $CFG_SHA --pgp-split-dir $V2 \
  --structures-dev-sha256 $(sum_of $V2 structures_dev.csv) --folds-sha256 $(sum_of $V2 dev_fold_assignments.csv) \
  --split-manifest-root cyp/artifacts/cyp_007/split_manifests --run-root $HOME/tripwire_models/run_root \
  --trial-index 121 --dataset $POOL \
  --dataset-sha256 b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278 \
  --original-split cyp/artifacts/cyp_baseline/molecule_split_assignments.csv \
  --original-split-sha256 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902 \
  --reference-dir t121_valinf_full_20261118/full_cells_000_149 \
  --executor-source-dir qualification/t121_executor_source_20261117 \
  --executor-source-sha256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b \
  --cells 0-149 --reference-tolerance 1e-5 --batch-size 256 --lgbm-threads 1 --torch-threads 1 --accelerator cpu --authorize-inference"

echo "== panel tests"
sh scripts/run_tests.sh cyp/tests/test_pgp_panel.py

echo "== sealed test scoring (once) at the frozen v2 threshold"
$RUN cyp/scripts/pgp_run.py test $MODEL --winners-config $WJ --winners-config-sha256 "$WSHA" \
  --structures-test $V2/structures_test.csv --structures-test-sha256 "$(sum_of $V2 structures_test.csv)" \
  --authorize-test-scoring --out-dir analysis/cyp_015_pgp_v2_test_20261211

echo "== panel input without the drugs that entered the supplement"
$RUN cyp/scripts/pgp_supp.py panel-input --panel-csv analysis/cyp_015_pgp_panel_input_20261211/panel_scored_rows.csv \
  --report $V2/supplement_report.json --report-sha256 "$(shasum -a 256 $V2/supplement_report.json | awk '{print $1}')" \
  --out-csv analysis/cyp_015_pgp_v2_panel_input_20261211.csv

echo "== panel re-read at v2"
$RUN cyp/scripts/pgp_panel.py $MODEL --winners-config $WJ --winners-config-sha256 "$WSHA" \
  --panel-csv analysis/cyp_015_pgp_v2_panel_input_20261211.csv \
  --panel-csv-sha256 "$(shasum -a 256 analysis/cyp_015_pgp_v2_panel_input_20261211.csv | awk '{print $1}')" \
  --out-dir analysis/cyp_015_pgp_v2_panel_20261211

echo "== hashes"
shasum -a 256 analysis/cyp_015_pgp_v2_test_20261211/* analysis/cyp_015_pgp_v2_panel_20261211/* analysis/cyp_015_pgp_v2_panel_input_20261211.csv
echo "STAGE 2 DONE"
