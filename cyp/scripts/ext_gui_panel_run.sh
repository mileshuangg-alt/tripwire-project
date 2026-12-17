#!/bin/sh
# GUI wiring inputs: score the 15 GUI panel drugs with the frozen hERG rung 3 head (D070/D071) and the pinned P-gp substrate
# scorer (D072). CPU, local, no Slurm. No sealed file is loaded and no label is read; no head, cutoff or manifest is changed.
# Usage: sh cyp/scripts/ext_gui_panel_run.sh herg | pgpsub   (run from the repository root; each writes a new output directory)
set -eu
RUN="uv run --frozen python -I"
PIN=analysis/gui_panel_pgp_20261211           # panel_input.csv and structures_map.csv, hash-pinned by the P-gp inhibition wiring
OUT=analysis/gui_panel_ext_20261217
h() { shasum -a 256 "$1" | awk '{print $1}'; }
MODEL="--run-root $HOME/tripwire_models/run_root --trial-index 121 --dataset cyp/data/cyp-challenge-TRAIN_inhibition.csv \
  --dataset-sha256 b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278 \
  --original-split cyp/artifacts/cyp_baseline/molecule_split_assignments.csv \
  --original-split-sha256 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902 \
  --reference-dir t121_valinf_full_20261118/full_cells_000_149 --executor-source-dir qualification/t121_executor_source_20261117 \
  --executor-source-sha256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b --cells 0-149 \
  --split-manifest-root cyp/artifacts/cyp_007/split_manifests --reference-tolerance 1e-5 --batch-size 256 \
  --lgbm-threads 1 --torch-threads 1 --accelerator cpu --authorize-inference"
mkdir -p $OUT
case "$1" in
herg)
  HS=analysis/herg_001_split_20261215
  $RUN cyp/scripts/herg_panel.py score $MODEL \
    --config cyp/artifacts/d068_herg/herg_config_v1.json --config-sha256 3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814 \
    --challenger-config cyp/artifacts/d068_herg/herg_challenger_config_v1.json --challenger-config-sha256 404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2 \
    --herg-split-dir $HS --structures-dev-sha256 a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311 \
    --folds-sha256 5ab0b08f3c4a5866f364097725d1b44dd0f8ceac45d6ad40f2d2d6908145b933 \
    --head-config cyp/artifacts/d068_herg/herg_head_rung3_v1.json --head-config-sha256 c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a \
    --dev-threshold-table analysis/herg_001_challenger_threshold_20261216/rung3_threshold_table.csv \
    --dev-threshold-table-sha256 081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24 \
    --dev-run-dir analysis/herg_001_challenger_run_20261216 \
    --panel-csv $PIN/panel_input.csv --panel-csv-sha256 "$(h $PIN/panel_input.csv)" --out-dir $OUT/herg_scoring
  $RUN cyp/scripts/herg_panel.py compose --head-config cyp/artifacts/d068_herg/herg_head_rung3_v1.json \
    --head-config-sha256 c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a \
    --panel-scores $OUT/herg_scoring/herg_panel_scores.csv --panel-scores-sha256 "$(h $OUT/herg_scoring/herg_panel_scores.csv)" \
    --member-probs $OUT/herg_scoring/herg_panel_member_probs.npy --member-probs-sha256 "$(h $OUT/herg_scoring/herg_panel_member_probs.npy)" \
    --structures-map $PIN/structures_map.csv --structures-map-sha256 "$(h $PIN/structures_map.csv)" --out-csv $OUT/panel_herg.csv
  shasum -a 256 $OUT/panel_herg.csv $OUT/herg_scoring/*; cat $OUT/panel_herg.csv ;;
pgpsub)
  SM=analysis/cyp_017_pgpsub_heads_20261217
  OMP_NUM_THREADS=1 $RUN cyp/scripts/pgpsub_panel.py score $MODEL \
    --config cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json --config-sha256 40e01278d37f46ddb37507148cb18803dbaabdcd364ccd83bed6351fa8a2e032 \
    --scorer-manifest-dir $SM --scorer-manifest-sha256 "$(h $SM/pgpsub_scorer_manifest.json)" \
    --panel-csv $PIN/panel_input.csv --panel-csv-sha256 "$(h $PIN/panel_input.csv)" --out-dir $OUT/pgpsub_scoring
  $RUN cyp/scripts/pgpsub_panel.py compose --scorer-manifest-dir $SM --scorer-manifest-sha256 "$(h $SM/pgpsub_scorer_manifest.json)" \
    --panel-scores $OUT/pgpsub_scoring/pgpsub_panel_scores.csv --panel-scores-sha256 "$(h $OUT/pgpsub_scoring/pgpsub_panel_scores.csv)" \
    --member-probs $OUT/pgpsub_scoring/pgpsub_panel_member_probs.npy --member-probs-sha256 "$(h $OUT/pgpsub_scoring/pgpsub_panel_member_probs.npy)" \
    --structures-map $PIN/structures_map.csv --structures-map-sha256 "$(h $PIN/structures_map.csv)" --out-csv $OUT/panel_pgpsub.csv
  shasum -a 256 $OUT/panel_pgpsub.csv $OUT/pgpsub_scoring/*; cat $OUT/panel_pgpsub.csv ;;
*) echo "usage: sh cyp/scripts/ext_gui_panel_run.sh herg|pgpsub" >&2; exit 2 ;;
esac
