# Data and model files

## In git

| Location | Contents |
|---|---|
| `cyp/data/` | CYP challenge data files |
| `pxr/data/` | PXR challenge release and unblinded held-out labels |
| `cyp/artifacts/`, `pxr/artifacts/` | Frozen configurations, split assignments, descriptors, pins, evaluation outputs |
| `analysis/` | Analysis outputs, including the saved 15-drug GUI panel run |
| `qualification/`, `artifacts/`, `d021_launch/`, `d022_launch/` | Qualification and closure evidence |
| `gui_backend/data/` | Inputs of the GUI report, with sources in `SOURCES.json` |

Treat these as frozen evidence.

## Not in git

`configs/model_artifacts.json` lists each file below with its size and SHA-256, plus the symlinks the
model folder needs.

| Group | Needed by | In the model folder | In the repository |
|---|---|---|---|
| `cyp_potency` | GUI | 150 cell folders and the trial proposal, about 3.7 GB | `t121_valinf_full_20261118/full_cells_000_149/` (reference predictions for the load check) |
| `pxr_potency` | GUI | 10 final runs and the final plan, about 0.2 GB | none |
| `screen` | GUI | screen inputs, checkpoints and `corehpc_mirror/`, about 0.4 GB | two files under `t121_d029_build_20261126/` (the other link targets are tracked) |
| `tests` | some tests | none | `pxr/artifacts/pxr004_weights/chemeleon_mp.pt`, `t121_production_chain_20261117.tar.gz` |

The model folder is `$TRIPWIRE_MODELS`, or `~/tripwire_models` if that is unset.

These files cannot be rebuilt by the setup scripts. If one is missing or differs, the scripts stop and
name it; get the original file.

Loading checkpoints unpickles them, so only unpack a bundle that you received from a source you trust.

## Package the files (on a machine that has them)

From the repository root. Check first:

```bash
uv run --frozen python scripts/check_artifacts.py
```

Model folder files:

```bash
uv run --frozen python scripts/check_artifacts.py --list models | COPYFILE_DISABLE=1 tar -C "${TRIPWIRE_MODELS:-$HOME/tripwire_models}" -cf "$HOME/tripwire_models_bundle.tar" -T -
```

Repository files, including the two test-only files:

```bash
uv run --frozen python scripts/check_artifacts.py --list repo --group cyp_potency --group pxr_potency --group screen --group tests | COPYFILE_DISABLE=1 tar -C . -cf "$HOME/tripwire_repo_extras.tar" -T -
```

The model list holds only the files the manifest names, not everything in the model folder, and no
symlinks.

## Install the files (on the new machine)

Copy both archives to the home folder, then run these from the repository root.

```bash
mkdir -p "${TRIPWIRE_MODELS:-$HOME/tripwire_models}"
```

```bash
tar -C "${TRIPWIRE_MODELS:-$HOME/tripwire_models}" -xf "$HOME/tripwire_models_bundle.tar"
```

```bash
tar -C . -xf "$HOME/tripwire_repo_extras.tar"
```

```bash
uv run --frozen python scripts/link_model_mirror.py
```

```bash
uv run --frozen python scripts/check_artifacts.py
```

The check should end with `0 problem(s)`. Add `--group tests` to check the test-only files.

Some links in the model folder point into the repository with absolute paths. If the repository moves,
delete those links and run `link_model_mirror.py` again.

## Not covered

- Cluster environments and paths (`/scratch/user/...` in the SLURM scripts and pins) are not
  reproduced by this setup.
- `external/ActFound` (vendored upstream source and datasets, ignored by git) is not in the manifest.
  Tests that need it skip when it is absent.
