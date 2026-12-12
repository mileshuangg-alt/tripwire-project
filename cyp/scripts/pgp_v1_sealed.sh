#!/bin/sh
# D056 shipping read: ONE sealed test scoring with the v1 winner (arm C, frozen threshold 0.4012973786666666).
# Run from the repo root. Single use: the output directory is exclusive. CPU, local, no Slurm.
set -eu
RUN="uv run --frozen python -I"
CFG=cyp/artifacts/d056_pgp/pgp_config_v1.json
CFG_SHA=62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1
WJ=cyp/artifacts/d056_pgp/pgp_winners_v1.json
WSHA=5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78
V1=analysis/cyp_015_pgp_split_20261211
sum_of() { awk -v f="$2" '$2==f{print $1}' "$1/SHA256SUMS"; }
[ "$(shasum -a 256 $WJ | awk '{print $1}')" = "$WSHA" ]
$RUN cyp/scripts/pgp_run.py test --config $CFG --config-sha256 $CFG_SHA --pgp-split-dir $V1 \
  --structures-dev-sha256 "$(sum_of $V1 structures_dev.csv)" --folds-sha256 "$(sum_of $V1 dev_fold_assignments.csv)" \
  --split-manifest-root cyp/artifacts/cyp_007/split_manifests --run-root "$HOME/tripwire_models/run_root" \
  --trial-index 121 --dataset cyp/data/cyp-challenge-TRAIN_inhibition.csv \
  --dataset-sha256 b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278 \
  --original-split cyp/artifacts/cyp_baseline/molecule_split_assignments.csv \
  --original-split-sha256 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902 \
  --reference-dir t121_valinf_full_20261118/full_cells_000_149 \
  --executor-source-dir qualification/t121_executor_source_20261117 \
  --executor-source-sha256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b \
  --cells 0-149 --reference-tolerance 1e-5 --batch-size 256 --lgbm-threads 1 --torch-threads 1 --accelerator cpu \
  --authorize-inference --winners-config $WJ --winners-config-sha256 $WSHA \
  --structures-test $V1/structures_test.csv --structures-test-sha256 "$(sum_of $V1 structures_test.csv)" \
  --authorize-test-scoring --out-dir analysis/cyp_015_pgp_v1_test_20261211
shasum -a 256 analysis/cyp_015_pgp_v1_test_20261211/*
