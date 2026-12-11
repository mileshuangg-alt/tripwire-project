"""Tripwire PXR-005 data (D037): pEC50 + Emax two-head arm. Authorizes no run by itself.

Inputs are the pinned OpenADMET PXR release TRAIN table (4,139 molecules), the frozen D014
split assignments (selection stage only) and the 513 TEST_BLINDED structures (SMILES only,
prediction only). Everything is hash-verified against ``pxr005_config.json``.

Firewall: the unblinded test labels live under ``pxr/data/openadmet_pxr_heldout_labels_*``.
No function here reads any path that contains the forbidden fragment, and the D014 holdout
partition (consumed) is never used for selection or evaluation.

Usage (repository root, run by the user):
    python -I pxr/scripts/pxr005_data.py audit --out-dir pxr/artifacts/pxr005_data
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

CONFIG_PATH = Path(__file__).with_name("pxr005_config.json")
CONFIG = json.loads(CONFIG_PATH.read_text())

PRIMARY = "pEC50"
SECOND = "Emax_log2FC"
TASKS = (PRIMARY, SECOND)
SOURCE_COLUMNS = {"pEC50": PRIMARY, CONFIG["targets"]["second_source_column"]: SECOND}
NAME, SMILES_COLUMN = "Molecule Name", "SMILES"
FORBIDDEN = CONFIG["firewall"]["forbidden_path_fragment"]
HOLDOUT_LABEL = CONFIG["firewall"]["consumed_holdout_split_label"]


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def guard_path(path) -> Path:
    """Refuse any path that points into the firewalled label folder."""
    p = Path(path)
    if FORBIDDEN in str(p.resolve()).lower() or FORBIDDEN in str(p).lower():
        raise PermissionError(f"{p} is inside the firewalled test-label folder; PXR-005 never reads it")
    return p


def _repo(path: str, root: Path | None = None) -> Path:
    return guard_path((root or REPO_ROOT) / path)


def verify_file(path: Path, expected: str) -> str:
    actual = sha256(guard_path(path))
    if actual != expected:
        raise RuntimeError(f"{path} sha256 {actual} != expected {expected}")
    return actual


# ------------------------------------------------------------------------------- loading
def load_train(root: Path | None = None) -> tuple[pd.DataFrame, dict]:
    """All TRAIN rows with pEC50 and Emax (log2FC). Rows are excluded only for a documented reason.

    Returns (kept frame, audit dict). The audit lists every excluded row with its reason; an
    empty list means none were excluded. OADMET-0003727 is always reported explicitly.
    """
    inputs = CONFIG["inputs"]
    path = _repo(f"{inputs['release_dir']}/{inputs['train_file']}", root)
    train_hash = verify_file(path, inputs["train_sha256"])
    raw = pd.read_csv(path)
    if len(raw) != inputs["expected_train_rows"]:
        raise ValueError(f"TRAIN has {len(raw)} rows; expected {inputs['expected_train_rows']}")
    if raw[NAME].duplicated().any():
        raise ValueError("TRAIN has duplicate Molecule Names")
    missing = [c for c in SOURCE_COLUMNS if c not in raw.columns]
    if missing:
        raise ValueError(f"TRAIN is missing columns {missing}")
    frame = raw[[NAME, SMILES_COLUMN, *SOURCE_COLUMNS]].rename(columns=SOURCE_COLUMNS).copy()
    frame.insert(0, "row_id", frame[NAME])

    reasons: dict[str, str] = {}
    for _, r in frame.iterrows():
        bad = [t for t in TASKS if not np.isfinite(r[t])]
        if bad:
            reasons[r["row_id"]] = "non-finite " + ", ".join(bad)
        elif not _smiles_ok(r[SMILES_COLUMN]):
            reasons[r["row_id"]] = "SMILES not parseable by RDKit"
    kept = frame[~frame["row_id"].isin(reasons)].reset_index(drop=True)
    explicit = inputs["explicit_report_row"]
    hit = frame[frame["row_id"] == explicit]
    audit = {
        "train_sha256": train_hash,
        "n_raw": int(len(raw)),
        "n_kept": int(len(kept)),
        "excluded": [{"row_id": k, "reason": v} for k, v in reasons.items()],
        "explicit_row": {
            "row_id": explicit,
            "present": bool(len(hit)),
            "kept": bool(explicit in set(kept["row_id"])),
            "pEC50": float(hit[PRIMARY].iloc[0]) if len(hit) else None,
            "Emax_log2FC": float(hit[SECOND].iloc[0]) if len(hit) else None,
            "note": "descriptor-ineligible in PXR-002 (excluded there); kept here (descriptor-free inputs, D020/D037)",
        },
        "target_summary": {
            t: {"mean": float(kept[t].mean()), "sd": float(kept[t].std(ddof=0)),
                "min": float(kept[t].min()), "max": float(kept[t].max())} for t in TASKS
        },
    }
    return kept, audit


def _smiles_ok(smiles) -> bool:
    from rdkit import Chem  # local import: tests that need no RDKit stay light

    return isinstance(smiles, str) and Chem.MolFromSmiles(smiles) is not None


def attach_split(frame: pd.DataFrame, root: Path | None = None) -> pd.DataFrame:
    """Add the frozen D014 partition (train / validation / holdout) to the kept rows."""
    inputs = CONFIG["inputs"]
    path = _repo(inputs["split_assignments"], root)
    verify_file(path, inputs["split_assignments_sha256"])
    split = pd.read_csv(path).set_index(NAME)["split"]
    out = frame.copy()
    out["split"] = out[NAME].map(split)
    if out["split"].isna().any():
        raise ValueError("a TRAIN molecule is missing from the frozen split assignments")
    return out


def selection_frames(framed: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """D014 train and validation partitions; the consumed holdout partition is never returned."""
    train = framed[framed["split"] == "train"].reset_index(drop=True)
    val = framed[framed["split"] == "validation"].reset_index(drop=True)
    if set(train["row_id"]) & set(val["row_id"]):
        raise RuntimeError("train and validation overlap")
    return train, val


def full_frame(framed: pd.DataFrame) -> pd.DataFrame:
    """Every labelled TRAIN row (final refit, D037). The 513 blinded structures are never in it."""
    return framed.drop(columns=["split"]).reset_index(drop=True)


def load_test_blinded(root: Path | None = None) -> pd.DataFrame:
    """The 513 blinded structures: identifiers and SMILES only; no label column may exist."""
    inputs = CONFIG["inputs"]
    path = _repo(f"{inputs['release_dir']}/{inputs['test_blinded_file']}", root)
    df = pd.read_csv(path)
    if list(df.columns) != [NAME, SMILES_COLUMN]:
        raise ValueError(f"TEST_BLINDED columns {list(df.columns)}; expected only {[NAME, SMILES_COLUMN]}")
    if len(df) != inputs["expected_test_blinded_rows"]:
        raise ValueError(f"TEST_BLINDED has {len(df)} rows; expected {inputs['expected_test_blinded_rows']}")
    return df


# -------------------------------------------------------------------------- datasets
def frame_to_dataset(frame: pd.DataFrame, with_labels: bool = True):
    """Descriptor-free MoleculeDataset over (pEC50, Emax); unlabelled frames get NaN targets."""
    from chemprop import data
    from pxr.scripts.pxr004_data import make_featurizer

    ys = (
        frame[list(TASKS)].to_numpy(dtype=np.float64)
        if with_labels else np.full((len(frame), len(TASKS)), np.nan)
    )
    points = [data.MoleculeDatapoint.from_smi(s, y) for s, y in zip(frame[SMILES_COLUMN].tolist(), ys)]
    return data.MoleculeDataset(points, featurizer=make_featurizer())


def build_datasets(train: pd.DataFrame, validation: pd.DataFrame | None) -> dict:
    """Scaler fit on the training labels only. Validation targets stay in original units."""
    ds_train = frame_to_dataset(train)
    scaler = ds_train.normalize_targets()
    out = {"train": ds_train, "y_scaler": scaler, "n_train": len(train)}
    if validation is not None:
        out["validation"] = frame_to_dataset(validation)
    return out


# ----------------------------------------------------------------------------- audit
def build_audit(root: Path | None = None) -> dict:
    kept, audit = load_train(root)
    framed = attach_split(kept, root)
    train, val = selection_frames(framed)
    counts = framed["split"].value_counts().to_dict()
    audit["split_counts_of_kept_rows"] = {k: int(v) for k, v in counts.items()}
    audit["selection_stage"] = {"train": len(train), "validation": len(val),
                                "consumed_holdout_unused": int(counts.get(HOLDOUT_LABEL, 0))}
    audit["final_refit_rows"] = int(len(full_frame(framed)))
    audit["test_blinded_rows"] = int(len(load_test_blinded(root)))
    audit["test_labels_read"] = False
    return audit


def audit_markdown(audit: dict) -> str:
    e, x = audit["explicit_row"], audit["excluded"]
    lines = [
        "# PXR-005 training-data report (D037)", "",
        f"- TRAIN file sha256 `{audit['train_sha256']}`; {audit['n_raw']} rows, {audit['n_kept']} kept.",
        f"- Excluded rows: {len(x)}" + ("" if x else " (none: every row has finite pEC50 and Emax and a parseable SMILES)."),
    ]
    lines += [f"  - `{r['row_id']}`: {r['reason']}" for r in x]
    lines += [
        f"- Reported explicitly: `{e['row_id']}` present={e['present']}, kept={e['kept']}, "
        f"pEC50={e['pEC50']}, Emax_log2FC={e['Emax_log2FC']}. {e['note']}.",
        f"- Selection stage: D014 train {audit['selection_stage']['train']} / validation "
        f"{audit['selection_stage']['validation']}; the consumed D014 holdout partition "
        f"({audit['selection_stage']['consumed_holdout_unused']} rows) is not used for selection or evaluation.",
        f"- Final refit: {audit['final_refit_rows']} labelled TRAIN rows (all, including the holdout partition and validation).",
        f"- Prediction only: {audit['test_blinded_rows']} TEST_BLINDED structures; test labels read: {audit['test_labels_read']}.",
        "", "| target | mean | SD | min | max |", "|---|---|---|---|---|",
    ]
    for t, s in audit["target_summary"].items():
        lines.append(f"| {t} | {s['mean']:.4f} | {s['sd']:.4f} | {s['min']:.4f} | {s['max']:.4f} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("audit")
    a.add_argument("--out-dir", required=True, type=Path)
    args = p.parse_args()
    if args.command == "audit":
        audit = build_audit()
        out = Path(args.out_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "data_audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
        (out / "data_report.md").write_text(audit_markdown(audit))
        print(audit_markdown(audit))


if __name__ == "__main__":
    main()
