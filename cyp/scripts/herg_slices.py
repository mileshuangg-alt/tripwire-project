"""Build the report-only assay-class slice table for the hERG head (D068 section 4).

Reads the pinned ChEMBL hERG (CHEMBL240) IC50 pages, keeps nM, exact-relation ("="), non-duplicate values,
classifies each activity's assay description with the keyword rules frozen in the config, and writes one row
per ChEMBL compound (full InChIKey): its set of assay classes and its slice. The slice table is built once,
hashed, and then read by `herg_run split`; it never enters model selection. No model, no sealed partition.

Usage: python -I herg_slices.py --config C --config-sha256 H --chembl-dir D --out-dir O
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import herg_data as hd  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

SLICE_COLUMNS = ("ik", "classes", "n_exact", "slice")


class SliceStop(RuntimeError):
    """A condition that stops the build."""


def keep_activity(a: dict) -> bool:
    """nM units, exact relation, numeric positive value, not a flagged potential duplicate."""
    try:
        value = float(a.get("standard_value"))
    except (TypeError, ValueError):
        return False
    return (a.get("standard_units") == "nM" and a.get("standard_relation") == "=" and value > 0
            and not a.get("potential_duplicate"))


def build_slice_rows(activities, rules: dict, ik_fn) -> tuple:
    """(rows, summary). Pure given `ik_fn(smiles) -> InChIKey or None`."""
    by_ik, kept, no_ik = {}, 0, 0
    for a in activities:
        if not keep_activity(a):
            continue
        ik = ik_fn(a.get("canonical_smiles"))
        if ik is None:
            no_ik += 1
            continue
        kept += 1
        entry = by_ik.setdefault(ik, {"classes": set(), "n": 0})
        entry["classes"].add(hd.classify_description(a.get("assay_description"), rules))
        entry["n"] += 1
    rows = [{"ik": ik, "classes": "|".join(sorted(e["classes"])), "n_exact": e["n"],
             "slice": hd.slice_from_classes(e["classes"])} for ik, e in sorted(by_ik.items())]
    counts = {s: sum(1 for r in rows if r["slice"] == s) for s in hd.SLICES}
    return rows, {"activities_kept": kept, "activities_without_inchikey": no_ik, "compounds": len(rows),
                  "compounds_by_slice": counts}


def _ik(smiles):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    if not isinstance(smiles, str) or not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToInchiKey(mol) if mol is not None else None


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "config-sha256", "chembl-dir", "out-dir"):
        parser.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)
    td.sha256_file(args.config)
    if td.sha256_file(args.config) != args.config_sha256:
        raise SliceStop("config hash mismatch.")
    cfg = td.read_json(args.config)
    chembl_dir = Path(args.chembl_dir)
    sums = chembl_dir / "SHA256SUMS"
    if td.sha256_file(sums) != cfg["chembl_for_slices"]["sha256sums_sha256"]:
        raise SliceStop("ChEMBL pin SHA256SUMS hash differs from the config.")
    for line in sums.read_text().splitlines():
        digest, name = line.split("  ", 1)
        if td.sha256_file(chembl_dir / name) != digest:
            raise SliceStop(f"ChEMBL pin file {name} differs from SHA256SUMS.")
    pages = sorted(glob.glob(str(chembl_dir / "act_*.json")))
    if not pages:
        raise SliceStop("No ChEMBL activity pages found.")
    activities = [a for p in pages for a in td.read_json(p)["activities"]]
    out_dir = tr.new_output_dir(args.out_dir)
    rows, summary = build_slice_rows(activities, cfg["slices"], _ik)
    td.write_csv_exclusive(out_dir / "slice_table.csv", SLICE_COLUMNS, rows)
    report = {"decision": "D068", "mode": "slices", "n_activities_read": len(activities), "pages": len(pages),
              "input_sha256": {"config": args.config_sha256, "chembl_sums": cfg["chembl_for_slices"]["sha256sums_sha256"]},
              "script_sha256": td.sha256_file(__file__), "data_script_sha256": td.sha256_file(SCRIPT_DIR / "herg_data.py"),
              "summary": summary, "slice_table_sha256": td.sha256_file(out_dir / "slice_table.csv")}
    td.write_json_exclusive(out_dir / "slice_report.json", report)
    print(json.dumps(report["summary"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
