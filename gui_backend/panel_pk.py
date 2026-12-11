"""Frozen drug-specific unbound Cmax and parent molecular weight for the panel (route 2, D044). Hash-pinned; fails closed."""
import csv
import math

from . import config
from . import panel as panel_mod
from .panel_report import ReportInputError, _check_hash


def load(panel: dict = None, cfg: dict = None) -> dict:
    """{drug: {"unbound_ug_per_ml", "mw", "unbound_uM"}} for exactly the panel drugs; uM = ug/mL * 1000 / parent MW."""
    cfg = cfg or config.PANEL_PK
    panel = panel or panel_mod.load_panel()
    _check_hash(cfg["path"], cfg["sha256"], "panel unbound Cmax table")
    _check_hash(cfg["source"], cfg["source_sha256"], "route 2 frozen input file")
    with open(cfg["path"], newline="") as handle:
        rows = {r["drug"]: r for r in csv.DictReader(handle)}
    if set(rows) != set(panel):
        raise ReportInputError(f"unbound Cmax table does not cover exactly the panel: {sorted(set(panel) ^ set(rows))}")
    out = {}
    for name in panel:
        try:
            ug, mw = float(rows[name]["unbound_cmax_ug_per_ml"]), float(rows[name]["parent_mw_g_per_mol"])
        except ValueError:
            raise ReportInputError(f"{name}: unbound Cmax or molecular weight is not numeric") from None
        if not (math.isfinite(ug) and math.isfinite(mw)) or ug <= 0 or mw <= 0:
            raise ReportInputError(f"{name}: unbound Cmax or molecular weight is not a positive finite number")
        out[name] = {"unbound_ug_per_ml": ug, "mw": mw, "unbound_uM": ug * 1000.0 / mw}
    return out
