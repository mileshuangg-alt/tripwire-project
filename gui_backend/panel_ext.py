"""Saved hERG and P-gp substrate scores for the 15 panel drugs (display notes only). No model is run here.

hERG: the frozen rung 3 head (D070, D071; cyp/artifacts/d068_herg/herg_head_rung3_v1.json), applied to the panel SMILES by
cyp/scripts/herg_panel.py. P-gp substrate: the pinned D072 scorer (analysis/cyp_017_pgpsub_heads_20261217), applied by
cyp/scripts/pgpsub_panel.py. Both files are composed per drug by cyp/scripts/panel_compose.py (itraconazole: equal-weight mean of
its four cis isomers). A drug is flagged when its 75-member mean score is at or above the frozen cutoff. A hash, coverage, cutoff or
flag inconsistency raises ReportInputError; the server then marks the feature unavailable, which the cards never show as negative.
"""
import csv
import json
import math

from . import config
from . import panel as panel_mod
from .panel_report import ReportInputError, _check_hash

COLUMNS = ("drug", "n_structures", "p_mean", "p_member_sd", "p_min_member", "p_max_member", "flag", "threshold", "head")


def _cutoff(cfg: dict) -> float:
    """The frozen cutoff from the hash-verified governing file (hERG head config or P-gp substrate scorer manifest)."""
    _check_hash(cfg["frozen"], cfg["frozen_sha256"], f"frozen {cfg['label']} file")
    with open(cfg["frozen"]) as handle:
        raw = json.load(handle)
    return float(raw["threshold"]["value"] if cfg["label"] == "hERG" else raw["cutoff"])


def _load(cfg: dict, panel: dict = None) -> dict:
    panel = panel or panel_mod.load_panel()
    label = cfg["label"]
    _check_hash(cfg["predictions"], cfg["predictions_sha256"], f"saved panel {label} scores")
    cutoff = _cutoff(cfg)
    with open(cfg["predictions"], newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise ReportInputError(f"saved panel {label} scores lack columns: {missing}")
        rows = list(reader)
    by_drug = {r["drug"]: r for r in rows}
    if set(by_drug) != set(panel) or len(rows) != len(panel):
        raise ReportInputError(f"saved panel {label} scores do not cover exactly the panel: {sorted(set(panel) ^ set(by_drug))}")
    out = {}
    for name, d in panel.items():
        r = by_drug[name]
        try:
            p, sd, thr, flag = float(r["p_mean"]), float(r["p_member_sd"]), float(r["threshold"]), int(r["flag"])
        except ValueError:
            raise ReportInputError(f"{name}: a saved {label} value is not numeric") from None
        if not all(math.isfinite(v) for v in (p, sd, thr)) or not 0.0 <= p <= 1.0:
            raise ReportInputError(f"{name}: a saved {label} value is not finite or not a probability")
        if int(r["n_structures"]) != len(d["weights"]) or r["head"] != cfg["head"]:
            raise ReportInputError(f"{name}: saved {label} identity differs from the GUI panel or the frozen head")
        if thr != cutoff or flag not in (0, 1) or flag != int(p >= cutoff):
            raise ReportInputError(f"{name}: saved {label} flag does not follow the frozen cutoff")
        out[name] = {"state": "ok", "p_mean": p, "p_member_sd": sd, "flag": bool(flag), "cutoff": cutoff}
    return out


def load_herg(panel: dict = None, cfg: dict = None) -> dict:
    """{drug: {"state": "ok", "p_mean", "p_member_sd", "flag" (bool), "cutoff"}} for exactly the panel drugs."""
    return _load(cfg or config.PANEL_HERG, panel)


def load_pgpsub(panel: dict = None, cfg: dict = None) -> dict:
    """Same shape, for the P-gp substrate head."""
    return _load(cfg or config.PANEL_PGPSUB, panel)
