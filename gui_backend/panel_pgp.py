"""Saved P-gp inhibition scores for the 15 panel drugs (perpetrator-side flag line, D056). No model is run here.

Source: analysis/gui_panel_pgp_20261211/panel_pgp.csv, hash-pinned in config.PANEL_PGP: the frozen v1 winner (arm C, 75-member mean,
cyp/artifacts/d056_pgp/pgp_winners_v1.json) applied to the panel SMILES by cyp/scripts/pgp_panel.py and combined per drug by
cyp/scripts/pgp_panel_gui.py (itraconazole: equal-weight mean of its four cis isomers). A drug is flagged when its score is at or above
the frozen threshold. A hash, coverage, threshold or flag inconsistency raises ReportInputError and the endpoint fails closed.
"""
import csv
import json
import math

from . import config
from . import panel as panel_mod
from .panel_report import ReportInputError, _check_hash

COLUMNS = ("drug", "n_structures", "p_mean", "p_member_sd", "p_min_member", "p_max_member", "flag", "threshold", "winner")


def load(panel: dict = None, cfg: dict = None) -> dict:
    """{drug: {"p_mean", "p_member_sd", "flag" (bool), "threshold"}} for exactly the panel drugs."""
    cfg = cfg or config.PANEL_PGP
    panel = panel or panel_mod.load_panel()
    _check_hash(cfg["predictions"], cfg["predictions_sha256"], "saved panel P-gp scores")
    _check_hash(cfg["winners"], cfg["winners_sha256"], "frozen P-gp winners config")
    with open(cfg["winners"]) as handle:
        frozen = json.load(handle)
    threshold = float(frozen["threshold"]["value"])
    with open(cfg["predictions"], newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise ReportInputError(f"saved panel P-gp scores lack columns: {missing}")
        rows = list(reader)
    by_drug = {r["drug"]: r for r in rows}
    if set(by_drug) != set(panel) or len(rows) != len(panel):
        raise ReportInputError(f"saved panel P-gp scores do not cover exactly the panel: {sorted(set(panel) ^ set(by_drug))}")
    out = {}
    for name, d in panel.items():
        r = by_drug[name]
        try:
            p, sd, thr, flag = float(r["p_mean"]), float(r["p_member_sd"]), float(r["threshold"]), int(r["flag"])
        except ValueError:
            raise ReportInputError(f"{name}: a saved P-gp value is not numeric") from None
        if not all(math.isfinite(v) for v in (p, sd, thr)) or not 0.0 <= p <= 1.0:
            raise ReportInputError(f"{name}: a saved P-gp value is not finite or not a probability")
        if int(r["n_structures"]) != len(d["weights"]) or r["winner"] != frozen["winner"]:
            raise ReportInputError(f"{name}: saved P-gp identity differs from the GUI panel or the frozen winner")
        if thr != threshold or flag not in (0, 1) or flag != int(p >= threshold):
            raise ReportInputError(f"{name}: saved P-gp flag does not follow the frozen threshold")
        out[name] = {"p_mean": p, "p_member_sd": sd, "flag": bool(flag), "threshold": thr}
    return out
