"""Per-drug "Predicted interaction profile" for the 15-drug panel, built from SAVED model outputs only.

Nothing here runs a model. Every value comes from the saved panel run
(analysis/gui_panel_predictions_20261128/run/panel_predictions.csv, hash-pinned in config.PANEL_REPORT).

Rules (fixed, from the FDA in vitro DDI criteria at one fixed scenario concentration, config.PANEL_REPORT):
  Inhibition, per isoform (CYP1A2, CYP2C9, CYP2D6, CYP3A4): IC50 (uM) = 10**(6 - pIC50);
      ratio R = 1 + scenario_uM / IC50; the isoform passes when R >= 1.25.
  Induction: three-seed mean 8.25 uM PXR screen log2fc (PXR_screen_log2fc_mean3); passes when >= 1.0 (2-fold).
  State: INHIBITOR (inhibition only), INDUCER (induction only), MIXED (both), SILENT (neither).
A missing or non-finite required value gives state "unavailable", never a pass or a fail.
"""
import csv
import hashlib
import json
import math
from pathlib import Path

from . import config
from . import panel as panel_mod

ENZYMES = ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4")
SEEDS = ("20261125", "20261126", "20261127")
DETAIL_NOTES = [
    "IC50 is used as Ki.",
    "No time-dependent inhibition is considered.",
    "A vehicle baseline is assumed (the repository does not define it).",
    "The FDA 2-fold test is written for hepatocyte mRNA, not a reporter assay.",
    "Non-clinical.",
]
UNAVAILABLE_TEXT = "Predicted interaction profile unavailable: a required saved value is missing."


def joined(names) -> str:
    names = list(names)
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def classify(inhibited: bool, induced: bool) -> str:
    return {(True, True): "MIXED", (True, False): "INHIBITOR", (False, True): "INDUCER", (False, False): "SILENT"}[(inhibited, induced)]


def scenario_phrase() -> str:
    return f"at the {config.PANEL_REPORT['scenario_uM']:g} \u00b5M screening concentration"


def split_sentences(text: str) -> list:
    return [x if x.endswith(".") else x + "." for x in text.split(". ")]


def profile_sentence(state: str, passing, strongest=None) -> str:
    """The profile text for a state; passing = the isoforms that pass, in panel order; strongest = the passing isoform with
    the lowest IC50 (named only when two or more pass)."""
    most = f", most strongly {strongest}" if strongest and len(list(passing)) > 1 else ""
    if state == "MIXED":
        return (f"Opposing effects. Predicted to inhibit {joined(passing)} {scenario_phrase()}{most}, "
                "and to activate PXR (induction potential).")
    if state == "INHIBITOR":
        return (f"Predicted to inhibit {joined(passing)} {scenario_phrase()}{most}. "
                "No PXR activation predicted, so no induction expected.")
    if state == "INDUCER":
        return (f"Predicted to activate PXR (induction potential) {scenario_phrase()}. "
                "No CYP inhibition predicted, so no inhibition expected.")
    if state == "SILENT":
        return (f"No CYP inhibition or PXR activation predicted {scenario_phrase()}, "
                "so no interaction is expected through these pathways.")
    return UNAVAILABLE_TEXT


def inhibition_ratio(ic50_uM, scenario_uM=None):
    """R = 1 + scenario / IC50; None when the IC50 is missing or not positive."""
    scenario_uM = config.PANEL_REPORT["scenario_uM"] if scenario_uM is None else scenario_uM
    if ic50_uM is None or not math.isfinite(ic50_uM) or ic50_uM <= 0:
        return None
    return 1.0 + scenario_uM / ic50_uM


def inhibition_passes(ratio, cutoff=None):
    cutoff = config.PANEL_REPORT["inhibition_ratio_cutoff"] if cutoff is None else cutoff
    return None if ratio is None else ratio >= cutoff


def induction_passes(mean, cutoff=None):
    cutoff = config.PANEL_REPORT["induction_log2fc_cutoff"] if cutoff is None else cutoff
    if mean is None or not isinstance(mean, (int, float)) or not math.isfinite(mean):
        return None
    return mean >= cutoff


def profile(ratios: dict, mean) -> dict:
    """State and sentence from per-isoform ratios and the PXR mean; any missing input gives 'unavailable'."""
    passes = {e: inhibition_passes(ratios.get(e)) for e in ENZYMES}
    induced = induction_passes(mean)
    if induced is None or any(v is None for v in passes.values()):
        return {"state": "unavailable", "text": UNAVAILABLE_TEXT, "inhibited": [], "induced": None}
    passing = [e for e in ENZYMES if passes[e]]
    state = classify(bool(passing), induced)
    strongest = max(passing, key=lambda e: ratios[e]) if passing else None      # highest ratio = lowest IC50
    return {"state": state, "text": profile_sentence(state, passing, strongest), "inhibited": passing, "induced": induced,
            "strongest": strongest}


class ReportInputError(ValueError):
    pass


def _sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rel(path) -> str:
    path = Path(path)
    try:
        return str(path.relative_to(config.REPO))
    except ValueError:
        return str(path)


def _check_hash(path, expected, label):
    actual = _sha256(path)
    if actual != expected:
        raise ReportInputError(f"{label} differs from the pinned hash ({actual} != {expected}).")


def _read_csv(path, required, label):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise ReportInputError(f"{label} lacks columns: {missing}")
        return list(reader)


def parse_number(text):
    """Finite float, or None when the cell is empty, non-numeric, NaN or infinite. Never zero."""
    if text is None:
        return None
    try:
        value = float(str(text).strip())
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def uM_from_p(p):
    """uM = 10**(6 - p) for a pIC50 or pEC50 (molar units); None stays None."""
    if p is None or not math.isfinite(p):
        return None
    value = 10.0 ** (6.0 - p)
    return value if math.isfinite(value) else None


def _close(a, b, rel):
    return a is not None and b is not None and abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)


def load(panel: dict = None, cfg: dict = None) -> dict:
    """Validate the saved predictions and return {"drugs": {name: report}, "meta": {...}}; raises ReportInputError."""
    cfg = cfg or config.PANEL_REPORT
    panel = panel or panel_mod.load_panel()
    _check_hash(cfg["predictions"], cfg["predictions_sha256"], "saved predictions")

    pred_cols = ["drug", "pubchem_cid", "representation", "n_structures", "status", "PXR_pEC50", "PXR_EC50_uM",
                 "CYP3A4_IC50_uM", "PXR_screen_log2fc_mean3"] + [f"{e}_pIC50" for e in ENZYMES] \
        + [f"PXR_screen_log2fc_seed{s}" for s in SEEDS]
    preds = {r["drug"]: r for r in _read_csv(cfg["predictions"], pred_cols, "saved predictions")}
    names = list(panel)
    if set(preds) != set(names) or len(preds) != len(names):
        raise ReportInputError(f"saved predictions do not cover exactly the panel: {sorted(set(names) ^ set(preds))}")
    for n in names:
        r, d = preds[n], panel[n]
        if r["pubchem_cid"] != str(d["pubchem_cid"]) or r["representation"] != d["representation"] \
                or int(r["n_structures"]) != len(d["weights"]):
            raise ReportInputError(f"{n}: saved identity (CID, representation, n_structures) differs from the GUI panel")

    scenario = cfg["scenario_uM"]
    scenario_text = (f"Fixed {scenario:g} \u00b5M scenario. Inhibition passes when 1 + {scenario:g}/IC50 >= "
                     f"{cfg['inhibition_ratio_cutoff']:g}. Induction passes when the PXR screen log2fc >= "
                     f"{cfg['induction_log2fc_cutoff']:g} (2-fold).")
    drugs = {}
    for n in names:
        r, d = preds[n], panel[n]
        ok = r["status"] == "ok"
        cyp = {}
        for e in ENZYMES:
            p = parse_number(r[f"{e}_pIC50"]) if ok else None
            ic = uM_from_p(p)
            cyp[e] = {"pIC50": p, "ic50_uM": ic, "ratio": inhibition_ratio(ic, scenario)}
            cyp[e]["passes"] = inhibition_passes(cyp[e]["ratio"], cfg["inhibition_ratio_cutoff"])
        given = parse_number(r["CYP3A4_IC50_uM"])
        if ok and cyp["CYP3A4"]["ic50_uM"] is not None and not _close(given, cyp["CYP3A4"]["ic50_uM"], 1e-9):
            raise ReportInputError(f"{n}: saved CYP3A4 IC50 differs from 10**(6 - p)")
        p_ec = parse_number(r["PXR_pEC50"]) if ok else None
        ec50 = uM_from_p(p_ec)
        if ok and ec50 is not None and not _close(parse_number(r["PXR_EC50_uM"]), ec50, 1e-9):
            raise ReportInputError(f"{n}: saved EC50 differs from 10**(6 - p)")
        seeds = {s: parse_number(r[f"PXR_screen_log2fc_seed{s}"]) if ok else None for s in SEEDS}
        mean = parse_number(r["PXR_screen_log2fc_mean3"]) if ok else None
        fold = 2.0 ** mean if mean is not None else None
        prof = profile({e: cyp[e]["ratio"] for e in ENZYMES}, mean)
        drugs[n] = {
            "name": n, "display_name": d["display_name"],
            "identity": {"pubchem_cid": d["pubchem_cid"], "representation": d["representation"],
                         "n_structures": len(d["weights"]), "stereo_status": d["stereo_status"]},
            "saved_run_status": r["status"],
            "pxr": {"status": "ok" if ec50 is not None else "unavailable", "pEC50": p_ec, "ec50_uM": ec50,
                    "screen": {"seeds": seeds, "mean_log2fc": mean, "fold": fold,
                               "passes": induction_passes(mean, cfg["induction_log2fc_cutoff"])}},
            "cyp": cyp,
            "profile": {"state": prof["state"], "text": prof["text"], "strongest": prof.get("strongest"),
                        "sentences": split_sentences(prof["text"])},
            "detail": {"scenario": scenario_text, "scenario_uM": scenario, "state": prof["state"],
                       "inhibition_ratio_cutoff": cfg["inhibition_ratio_cutoff"],
                       "induction_log2fc_cutoff": cfg["induction_log2fc_cutoff"],
                       "induction_fold_cutoff": 2.0 ** cfg["induction_log2fc_cutoff"],
                       "notes": list(DETAIL_NOTES)},
        }
    states = [v["profile"]["state"] for v in drugs.values()]
    meta = {
        "source": "saved panel run", "run_date": cfg["run_date"], "fresh_run": False,
        "note": "Values shown come from the saved output of the live backend on " + cfg["run_date"] + ", not from a new run.",
        "files": {"predictions": _rel(cfg["predictions"]), "predictions_sha256": cfg["predictions_sha256"]},
        "scenario_uM": scenario, "inhibition_ratio_cutoff": cfg["inhibition_ratio_cutoff"],
        "induction_log2fc_cutoff": cfg["induction_log2fc_cutoff"],
        "state_counts": {s: states.count(s) for s in ("INHIBITOR", "INDUCER", "MIXED", "SILENT", "unavailable")},
        "n_drugs": len(drugs),
    }
    return {"drugs": drugs, "meta": meta}


def dumps(report: dict) -> str:
    return json.dumps(report, allow_nan=False)
