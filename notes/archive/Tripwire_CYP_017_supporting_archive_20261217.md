# Tripwire-CYP-017 Supporting Record

Supports `notes/Tripwire_CYP_017.md`. Dates: 2026-12-16 (opened), updated 2026-12-17.

## Code, config and test files (D072; uncommitted, untracked)

| File | SHA-256 | Note |
|---|---|---|
| `cyp/scripts/pgpsub_data.py` | `667c449413f49006f4efa72cd3d57b961b8f656e3fe6714420dce7447b99d674` | 2026-12-17; purge_by_blocks, reserved_candidate_blocks, reference_check_set, kinds reserved_reference and other_test_structures |
| `cyp/scripts/pgpsub_run.py` | `2ae248894ed37735baed66747a9cc6a29fcfb31721b60e1af836219a26443161` | 2026-12-17; purge before split, extra structure files, remaining-overlap stop, purge_detail.csv |
| `cyp/tests/test_pgpsub_pipeline.py` | `3db09be2d7945e422c73bcca6b11bdf5b1aed794e2b6c42440cc3d8896467f35` | 2026-12-17; 29 tests |
| `cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json` | `10fb5551ecab8a02f740fe520b9b0c2743a1085e16ee4bd8fd818f73a5ee1c47` | 2026-12-17; PXR train x5 and qHTS v2 pools, TEST-BLINDED protected file, reserve_rule uncontested_only, not_checked list |

Superseded values: `pgpsub_data.py` `c9229a2591d84c335534a33b6993858c11a4f4c30054df767adc0bf0a5c9f26e`; `pgpsub_run.py` `8c4ecd1b049c4c5d45682b5cc33bc3f2971c537f445454d602f00f19b305753a`; test file `b11b2c76b4452450287a3e07bd96c73cfc5b038fb5d7805eb755c8b0793143ed` (earlier `268d6ca200a04aca2839504b2c233dfdcb2679b5807f3274185ad1e1f3a9d2b9`); config `d23e542a3e7c728ac6f451f51dcf8440d94ea0332ea23e0a9245d481779441a1` (filled, pre-purge; earlier draft `1ad795a687fae3cc552c92e1d575ec3526008b80074694067d98ee41ec113b24`).

Test run: `sh scripts/run_tests.sh cyp/tests/test_pgpsub_pipeline.py`, 29 passed (reported by the main conversation; output not in this record).

Structure inputs added to the config: protected structure file `cyp-challenge-TEST-BLINDED.csv` SHA-256 `a342f8444a8dcb531ca12f3685293f0bd6c36ae9073f491e44a9bc1cc4b741f9` (750 rows; stands in for TDI test structures, equality unverified); report-only PXR TEST_BLINDED (513 rows).

## Esposito pin

Archive `ci0c00525_si_002.zip`: 7,469,762 bytes, SHA-256 `cc1ce8f9c3cf33f766b65fea200347c2f160b9ee6596a4a17e2f2245591554fc` (matches the value supplied; manual browser save; archive not stored). Earlier scripted fetch of https://doi.org/10.1021/acs.jcim.0c00525.s002 (redirect to `pubs.acs.org/doi/suppl/10.1021/acs.jcim.0c00525/suppl_file/ci0c00525_si_002.zip`) returned HTTP 403, Cloudflare challenge, not bypassed.

Pin directory `cyp/data/esposito_pgp_substrate_si002_2026-12-17/`:

| File | SHA-256 |
|---|---|
| `PROVENANCE.txt` | `59febac90bc282e767ca313158f210d8a92e63099500164c2b0140f1334c9244` |
| `public_dataset_human_pgp_1114_compounds.csv` (101,018 bytes, extracted unchanged) | `d575c9b334d79df87498d98a2c5ebba9f3a663d0faff8884d39b81b3bdfec478` |
| `SHA256SUMS` | (listing file; hash not recorded) |

License CC BY-NC 4.0 as listed on the deposit, supplied in the task instruction; the deposit page was not fetched by the session.

## Pre-purge split outputs (superseded; kept on disk)

Directory `analysis/cyp_017_pgpsub_split_20261217/`; all output hashes verified against its `SHA256SUMS`.

| Output | SHA-256 |
|---|---|
| structures_dev | `b4c37a250d5df5537aea4b786f31f7be7f0fd2095443fac3eae9792a84febfca` |
| structures_holdout | `a8c60cd143f3574e37ca6e3ca190e6b64be8f7776b64978acdf89a9473e5e502` |
| dev_fold_assignments | `cd8a417572fdf58ee316fe532dc6fd14d2a4b66751f600d203eeb97964f2e40b` |
| compounds | `de46943bc374a5e68fb32c13e42653f348bedd1b4706874bd4c565d6ccb7089c` |
| dev_fold_support | `c536bf88c4038a47dcb1059c439e92a65cf942dfae1420ee461f9cb7f0e842a7` |
| overlap_by_compound | `db8a7110757b707edf75fe54f3deb769329b1836e4d1418ce39dac36530fb0e6` |
| cleaning_report | `18ddc2adbe315c5a61c21d469817e250b34ca822282e09b0ca899c03a07a1c2d` |
| split_report.json | `ae63fd155b05caa3b4f1b0dd023dcacdf1a69bbed572d47c1214cf772bdf01fd` |

## Purged split outputs (current)

Directory `analysis/cyp_017_pgpsub_split_purged_20261217/`; all output hashes verified against its `SHA256SUMS` (0 failures). An earlier run of the edited code wrote a mislabeled "kept" count; that directory was deleted and the code fixed before this run.

| Output | SHA-256 |
|---|---|
| structures_dev | `4b53d01b0e64fdd6d1f9ecaae44fc83b4ea3645040d62b3af598994390763d30` |
| structures_holdout | `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a` |
| dev_fold_assignments | `1182de0870bb2aaab2dadda68c112648358aff7023d6549bf2f52f88343d3a6e` |
| compounds | `ca771209755bf0a1ea687678bf98a96216e9e740df4bbf7452c53d70b5481c44` |
| dev_fold_support | `7757c7eb2ec05af96dd1247bae8dcff7cfbf636259ae01ddc4fce07d514af346` |
| overlap_by_compound | `22ffc7c3dee286061923e7255798b3cc6bb24f214cf0b67eb1d1a8e2a3ab088c` |
| purge_detail | `7c79bb2d1b396d370f3cbe5710e12da38205773a4f6819a2e92e8bfe372c4b14` |
| cleaning_report | `f6211d3e021dfc9dc6c4c7d9ddf1548f94a373ae104bc6595bccfbca0ee0a911` |
| split_report.json | `0f97ee1f41e95409d8648662bf12c3d6116437892c2199750f461c3724b297f7` |

Independent recomputation (from output files and the four sealed manifests): sealed blocks 506, 235, 318 and 2,061; remaining overlap 0 for each; no block or group crosses development/holdout.

## Member mapping

Source: local cell plans under `~/tripwire_models/run_root/trials/trial_121` (150 plans); 75 members (repetition at most 5, fold at most 5); seeds 20261101 to 20261103 per (repetition, fold). Cross-check: `analysis/herg_001_race_20261215/herg_race_summary.json`. All 75 `best.ckpt` re-hashed equal to the recorded `checkpoint_sha256`; 0 mismatches.

## 38-drug list

`cyp/data/pgp_substrate_negatives_supplement_2026-12-11/pgp_substrate_negatives.csv`: SHA-256 `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c`; the Downloads copy and the repo copy match.

## Unchecked sets (audit incomplete)

hERG external test sets I, II, III (no label-free structure manifest; label-bearing files not opened); ActFound ChEMBL32 firewalled corpus (CoreHPC only; raw ChEMBL32 SQLite archive in the checkout with SHA-256 `8b00f349726e7cc0d84d25195c3bdf09f76089159a93eed58401932ad0cbdecd`, recorded in session 005); PXR DRC parquet not read.
