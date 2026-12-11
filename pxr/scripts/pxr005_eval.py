"""Tripwire PXR-005 validation-stage evaluation (D037). Authorizes no run by itself.

Reads the ``validation_predictions_best.csv`` of the select runs and reports, per head,
MAE / RMSE / Spearman per seed, for the seed-mean ensemble, and for the constant
training-mean floor. Descriptive only: these are the only internal performance numbers for the
arm (the final refit has no held-out score). Any path under the firewalled label folder, and
any prediction file whose rows are not exactly the D014 validation partition, is refused.

Usage (repository root, run by the user):
    python -I pxr/scripts/pxr005_eval.py --select-dirs <run_seed1> <run_seed2> <run_seed3> \
        --out-dir <eval_out>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pxr.scripts import pxr005_data as d  # noqa: E402
from pxr.scripts.pxr005_train import head_metrics  # noqa: E402

PRED_COLUMNS = ["row_id", "pEC50_true", "pEC50_pred", "Emax_true", "Emax_pred"]


def load_predictions(path: Path, expected_ids: list[str]) -> pd.DataFrame:
    df = pd.read_csv(d.guard_path(path))
    if list(df.columns) != PRED_COLUMNS:
        raise ValueError(f"{path} columns {list(df.columns)}; expected {PRED_COLUMNS}")
    if sorted(df["row_id"]) != sorted(expected_ids):
        raise ValueError(f"{path} rows are not exactly the D014 validation partition")
    return df.sort_values("row_id").reset_index(drop=True)


def _arrays(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    return (df[["pEC50_pred", "Emax_pred"]].to_numpy(dtype=np.float64),
            df[["pEC50_true", "Emax_true"]].to_numpy(dtype=np.float64))


def evaluate(pred_paths: list[Path]) -> dict:
    framed = d.attach_split(d.load_train()[0])
    train, val = d.selection_frames(framed)
    ids = val["row_id"].tolist()
    frames = [load_predictions(p, ids) for p in pred_paths]
    truth = frames[0][["pEC50_true", "Emax_true"]].to_numpy()
    for f in frames[1:]:
        if not np.allclose(f[["pEC50_true", "Emax_true"]].to_numpy(), truth):
            raise ValueError("seed prediction files disagree on the validation targets")
    by_id = val.set_index("row_id").loc[frames[0]["row_id"]]
    if not np.allclose(by_id[list(d.TASKS)].to_numpy(), truth):
        raise ValueError("prediction files' targets differ from the validation frame")

    per_seed = [head_metrics(*_arrays(f)) for f in frames]
    mean_pred = np.mean([_arrays(f)[0] for f in frames], axis=0)
    ensemble = head_metrics(mean_pred, truth)
    floor_pred = np.tile(train[list(d.TASKS)].mean().to_numpy(), (len(truth), 1))
    floor = head_metrics(floor_pred, truth)
    return {"n_validation": len(ids), "n_seeds": len(frames), "per_seed": per_seed,
            "seed_mean_ensemble": ensemble, "constant_training_mean_floor": floor,
            "descriptive_only": True, "test_or_holdout_labels_used": False}


def markdown(result: dict) -> str:
    lines = ["# PXR-005 validation-stage evaluation (descriptive only, D037)", "",
             f"{result['n_validation']} D014 validation molecules; {result['n_seeds']} seeds.", "",
             "| head | system | MAE | RMSE | Spearman |", "|---|---|---|---|---|"]
    for t in d.TASKS:
        for i, m in enumerate(result["per_seed"]):
            lines.append(f"| {t} | seed {i + 1} | {m[t]['mae']:.4f} | {m[t]['rmse']:.4f} | {m[t]['spearman']:.4f} |")
        for label, key in (("seed-mean ensemble", "seed_mean_ensemble"), ("constant train mean", "constant_training_mean_floor")):
            m = result[key][t]
            lines.append(f"| {t} | {label} | {m['mae']:.4f} | {m['rmse']:.4f} | {m['spearman']:.4f} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--select-dirs", nargs="+", required=True, type=Path)
    p.add_argument("--out-dir", required=True, type=Path)
    a = p.parse_args()
    result = evaluate([x / "validation_predictions_best.csv" for x in a.select_dirs])
    out = Path(a.out_dir)
    if (out / "evaluation.json").exists():
        raise RuntimeError(f"{out}/evaluation.json exists; refusing to overwrite")
    out.mkdir(parents=True, exist_ok=True)
    (out / "evaluation.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    (out / "evaluation.md").write_text(markdown(result))
    print(markdown(result))


if __name__ == "__main__":
    main()
