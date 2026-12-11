"""Builds the dated panel-heads CSV for the GUI: PXR-005 pEC50/Emax and TDI head outputs for the 15 panel drugs.

Inference only. Nothing is trained or fitted here.
  * PXR-005: the three final checkpoints (final_seed20261210/1/2) are hash-checked against the run's
    SHA256SUMS, then pxr005_train.predict_frame (CPU, eval mode) is run on each panel PXR SMILES.
    Per structure the three models are averaged (as predictions_test513.csv does); a multi-structure drug
    (itraconazole, four cis isomers) is averaged with its equal mixture weights.
  * TDI: panel_tdi_ensemble.csv written by `tdi_persist.py predict` from the persisted heads.

Usage (from the repository root, in the locked environment):
  uv run --frozen python -I scripts/build_panel_heads_csv.py --tdi-csv <panel_tdi_ensemble.csv> --out-dir <new dir>
"""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

RUN = REPO / "pxr/artifacts/pxr005_run_20261210"
SEEDS = (20261210, 20261211, 20261212)


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verified_checkpoints():
    sums = {}
    for line in (RUN / "SHA256SUMS").read_text().splitlines():
        digest, rel = line.split(None, 1)
        sums[rel.strip().lstrip("./")] = digest
    out = []
    for s in SEEDS:
        rel = f"final_seed{s}/final.ckpt"
        path = RUN / rel
        if sha256(path) != sums[rel]:
            raise SystemExit(f"{rel} differs from SHA256SUMS")
        out.append(path)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tdi-csv", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    if out_dir.exists():
        raise SystemExit(f"{out_dir} exists; refusing to overwrite")

    import pandas as pd
    from gui_backend import panel as panel_mod
    from pxr.scripts import pxr005_train as pt

    panel = panel_mod.load_panel()
    smiles, slices = [], {}
    for name, d in panel.items():
        slices[name] = (len(smiles), len(smiles) + len(d["pxr_smiles"]))
        smiles += d["pxr_smiles"]
    frame = pd.DataFrame({"Molecule Name": [f"panel_{i}" for i in range(len(smiles))], "SMILES": smiles})

    checkpoints = verified_checkpoints()
    per_model = np.stack([pt.predict_frame(c, frame) for c in checkpoints])       # (models, structures, 2)
    if not np.isfinite(per_model).all():
        raise SystemExit("non-finite PXR-005 prediction")

    tdi = {r["drug"]: r for r in csv.DictReader(open(args.tdi_csv, newline=""))}
    if set(tdi) != set(panel):
        raise SystemExit("TDI csv does not cover exactly the panel")

    rows = []
    for name, d in panel.items():
        a, b = slices[name]
        w = np.asarray(d["weights"], dtype=np.float64)
        mix = np.average(per_model[:, a:b, :], axis=1, weights=w)                   # (models, 2) after isomer mixture
        pec50, emax = float(mix[:, 0].mean()), float(mix[:, 1].mean())
        rows.append({
            "drug": name, "pubchem_cid": d["pubchem_cid"], "representation": d["representation"],
            "n_structures": len(d["weights"]), "status": "ok",
            "TDI_CYP3A4_prob_mean150": tdi[name]["TDI_CYP3A4_prob_mean150"],
            "TDI_CYP3A4_prob_member_sd": tdi[name]["TDI_CYP3A4_prob_member_sd"],
            "TDI_CYP2D6_prob_mean150": tdi[name]["TDI_CYP2D6_prob_mean150"],
            "TDI_CYP2D6_prob_member_sd": tdi[name]["TDI_CYP2D6_prob_member_sd"],
            "PXR005_pEC50": repr(pec50), "PXR005_EC50_uM": repr(10.0 ** (6.0 - pec50)),
            "PXR005_Emax_log2fc": repr(emax),
            "PXR005_pEC50_model_sd": repr(float(mix[:, 0].std(ddof=0))),
            "PXR005_Emax_model_sd": repr(float(mix[:, 1].std(ddof=0))),
        })
        for k, v in rows[-1].items():
            if isinstance(v, str) and k.startswith(("TDI", "PXR005")) and not math.isfinite(float(v)):
                raise SystemExit(f"{name}.{k} not finite")
    out_dir.mkdir(parents=True)
    path = out_dir / "panel_heads.csv"
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    manifest = {
        "csv": "panel_heads.csv", "csv_sha256": sha256(path), "n_drugs": len(rows),
        "pxr005_checkpoints": {str(c.relative_to(REPO)): sha256(c) for c in checkpoints},
        "pxr005_note": "mean over 3 final models per structure; EC50 uM = 10**(6 - mean pEC50); Emax = log2 fold change",
        "tdi_input": {"path": str(Path(args.tdi_csv).resolve().relative_to(REPO)), "sha256": sha256(args.tdi_csv)},
        "script_sha256": sha256(__file__),
        "inference_only": True,
    }
    (out_dir / "panel_heads_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"csv_sha256": manifest["csv_sha256"], "n_drugs": len(rows)}))


if __name__ == "__main__":
    main()
