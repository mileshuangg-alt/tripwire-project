"""Saved panel head outputs for the results card: 3A4/2D6 TDI probability and PXR-005 pEC50/Emax (no model is run here).

Source: analysis/gui_panel_heads_20261210/panel_heads.csv, hash-pinned in config.PANEL_HEADS (TDI heads D038 v3 persisted and
applied to the panel SMILES; PXR-005 three final checkpoints). Live inference never feeds these values; a hash or coverage
failure raises ReportInputError and the endpoint fails closed.
"""
import csv
import math

from . import config
from . import panel as panel_mod
from .panel_report import ReportInputError, _check_hash

COLUMNS = ("drug", "pubchem_cid", "representation", "n_structures", "status",
           "TDI_CYP3A4_prob_mean150", "TDI_CYP3A4_prob_member_sd", "TDI_CYP2D6_prob_mean150", "TDI_CYP2D6_prob_member_sd",
           "PXR005_pEC50", "PXR005_EC50_uM", "PXR005_Emax_log2fc", "PXR005_pEC50_model_sd", "PXR005_Emax_model_sd")
NUMERIC = COLUMNS[5:]


def load(panel: dict = None, cfg: dict = None) -> dict:
    """{drug: {numeric fields as floats}} for exactly the 15 panel drugs; raises ReportInputError on any problem."""
    cfg = cfg or config.PANEL_HEADS
    panel = panel or panel_mod.load_panel()
    _check_hash(cfg["predictions"], cfg["predictions_sha256"], "saved panel heads")
    with open(cfg["predictions"], newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise ReportInputError(f"saved panel heads lack columns: {missing}")
        rows = list(reader)
    by_drug = {r["drug"]: r for r in rows}
    if set(by_drug) != set(panel) or len(rows) != len(panel):
        raise ReportInputError(f"saved panel heads do not cover exactly the panel: {sorted(set(panel) ^ set(by_drug))}")
    out = {}
    for name, d in panel.items():
        r = by_drug[name]
        if r["pubchem_cid"] != str(d["pubchem_cid"]) or r["representation"] != d["representation"] \
                or int(r["n_structures"]) != len(d["weights"]):
            raise ReportInputError(f"{name}: saved heads identity differs from the GUI panel")
        if r["status"] != "ok":
            raise ReportInputError(f"{name}: saved heads status is {r['status']!r}")
        values = {}
        for col in NUMERIC:
            try:
                v = float(r[col])
            except ValueError:
                raise ReportInputError(f"{name}.{col} is not numeric") from None
            if not math.isfinite(v):
                raise ReportInputError(f"{name}.{col} is not finite")
            values[col] = v
        out[name] = values
    return out
