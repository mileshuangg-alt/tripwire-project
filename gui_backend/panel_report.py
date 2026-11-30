"""Two-arm per-drug report for the 15-drug panel, built from SAVED model outputs and sourced exposure inputs.

Nothing here runs a model. Model values come from the saved panel run
(analysis/gui_panel_predictions_20261128/run/panel_predictions.csv, saved output of the live backend); exposure
inputs come from gui_backend/data/panel_report_20261128/. Every input file is hash-pinned in config.PANEL_REPORT.

Arm 1, CYP3A4 inhibition: predicted IC50 (uM) = 10**(6 - pIC50). Where a sourced regimen exists:
  unbound Cmax (uM) = Cmax_total (uM) * fu, with Cmax_total (uM) = Cmax * (1 if ug/mL, 0.001 if ng/mL) * 1000 / MW,
  ratio = unbound Cmax / predicted IC50 (a range when fu is a range), compared with the 0.02 reference ratio.
  This substitutes the assay IC50 for unbound Ki (unverified) and is an exploratory calculation only.
Arm 2, PXR reporter activation: predicted EC50 (uM) = 10**(6 - pEC50); fixed rule on the three-seed mean
  8.25 uM screen log2fc: strictly > 1 is "Predicted PXR reporter hit", otherwise "Hit not detected; activity not
  excluded". A missing or non-finite value is "unavailable", never a negative result.
The two arms are never combined, netted or turned into a clinical category. A missing value stays unavailable.
"""
import csv
import hashlib
import json
import math
import re
from pathlib import Path

from . import config
from . import panel as panel_mod

HIT_LABEL = "Predicted PXR reporter hit"
NO_HIT_LABEL = "Hit not detected; activity not excluded"
SCENARIO_NOTE = "Assumes assay IC50 approximates unbound Ki; not a clinical risk rating."
UNAVAILABLE_SCENARIO = "Exposure scenario unavailable."
SCENARIO_COLUMNS = [
    "drug", "regimen", "formulation", "population", "analyte", "cmax_total", "cmax_unit", "mw_g_per_mol",
    "mw_source_url", "cmax_total_uM", "fu_low", "fu_high", "fu_basis", "unbound_uM_low", "unbound_uM_high",
    "cmax_source_url", "fu_source_url", "read_method", "source_status", "evidence_status", "caveat", "note",
]
STATUS_COLUMNS = ["drug", "status", "reason"]
SCENARIO_STATUSES = {"scenario_available", "scenario_available_with_caveat", "scenario_available_with_assumption"}
GAP_STATUSES = {"gap", "gap_range_only"}
EVIDENCE_STATUSES = {"usable", "usable_with_caveat", "usable_with_assumption"}
UNIT_FACTOR = {"ug/mL": 1.0, "ng/mL": 0.001}
SEEDS = ("20261125", "20261126", "20261127")

# Saved-set evidence for the PXR rule: facts from a read-only audit (2026-11-28). These are NOT demo-panel
# statistics. The measured reference hit definition (log2fc > 1 and FDR < 0.05) uses FDR from the measured
# reference labels only; model predictions have no FDR.
PXR_RULE_EVIDENCE = {
    "rule": "Predicted PXR 8.25 uM screen three-seed mean log2fc > 1",
    "measured_hit_definition": "measured log2fc > 1 and measured FDR (fdr_bh) < 0.05 at 8.251e-06 M; FDR belongs to the "
                               "measured reference labels, not to the model predictions",
    "n": 197, "tp": 14, "fp": 4, "fn": 46, "tn": 133, "measured_hits": 60, "measured_non_hits": 137,
    "set": "197 saved screening compounds (160 primary-validation + 37 auxiliary-only); 11 further compounds whose "
           "group touches official-test structures were set aside",
    "files": ["analysis/cyp_010_screen_eval_20261125/inputs/screen_predictions.csv",
              "analysis/cyp_010_screen_input_set_20261125/screen_input_mapping.csv",
              "pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_single_concentration_TRAIN.csv",
              "pxr/artifacts/pxr004_monitor/pxr004_monitor_assignments.csv"],
    "exclusion_check": "None of the 197 appears in the stage-1 training or monitor assignments (checked by OCNT_ID), and "
                       "none shares a connectivity InChIKey with those molecules.",
    "limits": ["The three screen seeds share one monitor draw; this check used that shared artifact, not each seed's own "
               "run directory on CoreHPC (not in the repository).",
               "The rule missed most measured hits (sensitivity 14/60), so a negative is not reassuring.",
               "These counts describe saved screening compounds, not the 15 demo drugs; they do not validate the demo "
               "panel or any combined profile."],
}


# Short material qualifiers for the card profile, keyed by drug. They are used only where that drug's own sourced
# scenario rows carry the matching qualification (checked at load); they are never generalised to other drugs.
PROFILE_QUALIFIERS = {
    "ritonavir": ("older 2008 label regimen", "source_status", "not the current approved label"),
    "itraconazole": ("parent drug only", "caveat", "hydroxy-itraconazole"),
    "paroxetine": ("assumed unbound fraction", "caveat", "NOT at the"),
}


def regimen_label(regimen: str) -> str:
    """Short, explicit regimen label from a sourced regimen string: first segment, without duration/steady-state tags."""
    seg = regimen.split(",")[0].strip()
    seg = re.sub(r"\s+x\d+d$", "", seg)
    return re.sub(r"\s+steady state$", "", seg).strip()


def dose_phrase(labels) -> str:
    """'100, 200 and 400 mg qd' from labels sharing a unit/frequency; distinct units joined with '; '."""
    groups = {}
    for label in labels:
        m = re.match(r"^(\d+(?:\.\d+)?)\s*(.*)$", label)
        num, rest = (m.group(1), m.group(2)) if m else (label, "")
        groups.setdefault(rest, [])
        if num not in groups[rest]:
            groups[rest].append(num)
    parts = []
    for rest, nums in groups.items():
        text = nums[0] if len(nums) == 1 else ", ".join(nums[:-1]) + " and " + nums[-1]
        parts.append((text + " " + rest).strip())
    return "; ".join(parts)


def _regimen_phrase(rows) -> str:
    labels = [regimen_label(r["regimen"]) for r in rows]
    return "the evaluated " + dose_phrase(labels) + (" regimens" if len(set(labels)) > 1 else " regimen")


def interaction_profile(pxr_state: str, scenarios: list, qualifier: str = None) -> dict:
    """One short biological profile (at most two sentences) from the existing supported findings only.

    PXR: the fixed rule (three-seed mean log2fc > 1) -> 'Potential enzyme induction via PXR'; a non-trigger is never
    'inactive'. CYP3A4: an inhibition statement appears only where a sourced, explicitly named regimen has a ratio at or
    above the 0.02 reference; missing exposure inputs make the exposure assessment unavailable, not negative. No potency
    cutoff is invented, no regimen is silently chosen, and no cancellation, established induction, severity or safety
    claim is made.
    """
    rows = [x for x in scenarios if x["comparison"] != "unavailable"]
    flagged = [x for x in rows if x["comparison"] == "at_or_above"]
    border = [x for x in rows if x["comparison"] == "spans"]
    below = [x for x in rows if x["comparison"] == "below"]
    q = f" ({qualifier})" if qualifier and rows else ""
    if not rows:
        cyp, cyp_sentence, phrase = "unavailable", "CYP3A4 exposure assessment unavailable.", None
    elif flagged:
        cyp = "flagged"
        if len(flagged) == len(rows) and len(rows) > 1:
            phrase = f"all {len(rows)} evaluated regimens ({dose_phrase([regimen_label(x['regimen']) for x in rows])})"
        else:
            phrase = _regimen_phrase(flagged)
        rest = [x for x in rows if x not in flagged]
        tail = f" but not {dose_phrase([regimen_label(x['regimen']) for x in rest])}" if rest else ""
        cyp_sentence = f"Potential CYP3A4 inhibition at {phrase}{tail}{q}."
    elif border:
        cyp, phrase = "borderline", _regimen_phrase(border)
        cyp_sentence = f"CYP3A4 inhibition flag borderline at {phrase}{q}."
    else:
        cyp, phrase = "not_flagged", _regimen_phrase(below)
        cyp_sentence = f"No CYP3A4 inhibition flag at {phrase}{q}; not excluded."
    pxr_sentence = {"hit": "Potential enzyme induction via PXR.",
                    "not_detected": "No PXR induction signal detected; activity not excluded.",
                    }.get(pxr_state, "PXR signal unavailable.")
    if pxr_state == "hit" and cyp == "flagged":
        sentences = [f"Potential enzyme induction via PXR and potential CYP3A4 inhibition at {phrase}{tail}{q}.",
                     "Net effect not predicted."]
    elif cyp == "flagged":
        sentences = [cyp_sentence, pxr_sentence]
    else:
        sentences = [pxr_sentence, cyp_sentence]
    return {"text": " ".join(sentences), "sentences": sentences, "pxr": pxr_state, "cyp3a4_exposure": cyp}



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


def pxr_rule(mean, threshold=None):
    """Fixed rule on the three-seed mean: strictly greater than the threshold is a predicted hit."""
    threshold = config.PANEL_REPORT["pxr_rule_threshold"] if threshold is None else threshold
    if mean is None or not isinstance(mean, (int, float)) or not math.isfinite(mean):
        return {"state": "unavailable", "label": "PXR screen value unavailable",
                "reason": "the three-seed mean is missing or not finite"}
    if mean > threshold:
        return {"state": "hit", "label": HIT_LABEL}
    return {"state": "not_detected", "label": NO_HIT_LABEL}


def compare_to_reference(low, high, reference=None):
    """Compare a ratio (or range) with the reference ratio; 'at or above' includes equality."""
    reference = config.PANEL_REPORT["reference_ratio"] if reference is None else reference
    if low is None or high is None:
        return "unavailable"
    if high < reference:
        return "below"
    if low >= reference:
        return "at_or_above"
    return "spans"


def cmax_total_uM(cmax, unit, mw):
    if unit not in UNIT_FACTOR:
        raise ReportInputError(f"unsupported Cmax unit {unit!r}")
    if cmax is None or mw is None or mw <= 0:
        return None
    return cmax * UNIT_FACTOR[unit] * 1000.0 / mw


def _close(a, b, rel):
    return a is not None and b is not None and abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)


def scenario_row(raw: dict, ic50_uM) -> dict:
    """One regimen row: recomputed values (checked against the sourced file's stated values) and the ratio."""
    where = f"{raw['drug']} / {raw['regimen']!r}"
    cmax, mw = parse_number(raw["cmax_total"]), parse_number(raw["mw_g_per_mol"])
    fu_low, fu_high = parse_number(raw["fu_low"]), parse_number(raw["fu_high"])
    if None in (cmax, mw, fu_low, fu_high) or cmax <= 0 or mw <= 0:
        raise ReportInputError(f"{where}: Cmax, MW or fu is missing or not a positive number")
    if not (0 < fu_low <= fu_high <= 1):
        raise ReportInputError(f"{where}: fu must satisfy 0 < fu_low <= fu_high <= 1")
    if raw["evidence_status"] not in EVIDENCE_STATUSES:
        raise ReportInputError(f"{where}: unknown evidence_status {raw['evidence_status']!r}")
    total = cmax_total_uM(cmax, raw["cmax_unit"], mw)
    unb_low, unb_high = total * fu_low, total * fu_high
    stated = {"cmax_total_uM": (parse_number(raw["cmax_total_uM"]), total),
              "unbound_uM_low": (parse_number(raw["unbound_uM_low"]), unb_low),
              "unbound_uM_high": (parse_number(raw["unbound_uM_high"]), unb_high)}
    for key, (given, computed) in stated.items():
        if not _close(given, computed, 0.01):      # the file rounds to 4 to 5 places
            raise ReportInputError(f"{where}: stated {key} {given} disagrees with the recomputed {computed:.6g}")
    ratio_low = unb_low / ic50_uM if ic50_uM else None
    ratio_high = unb_high / ic50_uM if ic50_uM else None
    return {
        "regimen": raw["regimen"], "formulation": raw["formulation"], "population": raw["population"],
        "analyte": raw["analyte"], "evidence_status": raw["evidence_status"], "source_status": raw["source_status"],
        "caveat": raw["caveat"], "note": raw["note"], "read_method": raw["read_method"],
        "cmax_total": cmax, "cmax_unit": raw["cmax_unit"], "mw_g_per_mol": mw,
        "cmax_total_uM": total, "fu_low": fu_low, "fu_high": fu_high, "fu_basis": raw["fu_basis"],
        "unbound_uM_low": unb_low, "unbound_uM_high": unb_high,
        "ratio_low": ratio_low, "ratio_high": ratio_high,
        "comparison": compare_to_reference(ratio_low, ratio_high),
        "reference_ratio": config.PANEL_REPORT["reference_ratio"],
        "sources": {"cmax": raw["cmax_source_url"], "fu": raw["fu_source_url"], "molecular_weight": raw["mw_source_url"]},
        "conversion": "Cmax (uM) = Cmax x (1 if ug/mL, 0.001 if ng/mL) x 1000 / MW; unbound = Cmax (uM) x fu; "
                      "ratio = unbound Cmax / predicted IC50",
    }


def load(panel: dict = None, cfg: dict = None) -> dict:
    """Validate every input and return {"drugs": {name: report}, "meta": {...}}; raises ReportInputError."""
    cfg = cfg or config.PANEL_REPORT
    panel = panel or panel_mod.load_panel()
    for key, label in (("predictions", "saved predictions"), ("scenarios", "scenario inputs"), ("status", "panel status")):
        _check_hash(cfg[key], cfg[key + "_sha256"], label)

    pred_cols = ["drug", "pubchem_cid", "representation", "n_structures", "status", "CYP3A4_pIC50", "CYP3A4_IC50_uM",
                 "PXR_pEC50", "PXR_EC50_uM", "PXR_pEC50_aux_off", "CYP1A2_pIC50", "CYP2C9_pIC50", "CYP2D6_pIC50",
                 "CYP3A4_screen_log2fc", "PXR_screen_log2fc_mean3"] + [f"PXR_screen_log2fc_seed{s}" for s in SEEDS]
    preds = {r["drug"]: r for r in _read_csv(cfg["predictions"], pred_cols, "saved predictions")}
    names = list(panel)
    if set(preds) != set(names) or len(preds) != len(names):
        raise ReportInputError(f"saved predictions do not cover exactly the panel: {sorted(set(names) ^ set(preds))}")
    for n in names:
        r, d = preds[n], panel[n]
        if r["pubchem_cid"] != str(d["pubchem_cid"]) or r["representation"] != d["representation"] \
                or int(r["n_structures"]) != len(d["weights"]):
            raise ReportInputError(f"{n}: saved identity (CID, representation, n_structures) differs from the GUI panel")

    status_rows = _read_csv(cfg["status"], STATUS_COLUMNS, "panel status")
    status = {r["drug"]: r for r in status_rows}
    if len(status_rows) != len(status) or set(status) != set(names):
        raise ReportInputError("panel status must list each of the 15 panel drugs exactly once")

    scen_rows = _read_csv(cfg["scenarios"], SCENARIO_COLUMNS, "scenario inputs")
    by_drug = {}
    for r in scen_rows:
        if r["drug"] not in panel:
            raise ReportInputError(f"scenario row for a drug not in the panel: {r['drug']!r}")
        by_drug.setdefault(r["drug"], []).append(r)
    for n in names:
        has = n in by_drug
        st = status[n]["status"]
        if has and st not in SCENARIO_STATUSES:
            raise ReportInputError(f"{n}: has scenario rows but status is {st!r}")
        if not has and st not in GAP_STATUSES:
            raise ReportInputError(f"{n}: status {st!r} promises a scenario but no rows exist")

    for n, (_, field, needle) in PROFILE_QUALIFIERS.items():
        if n in panel and not any(needle in x[field] for x in by_drug.get(n, [])):
            raise ReportInputError(f"{n}: profile qualifier is not supported by its sourced scenario rows ({field} lacks {needle!r})")

    drugs = {}
    for n in names:
        r, d = preds[n], panel[n]
        ok = r["status"] == "ok"
        p_ic, p_ec = (parse_number(r["CYP3A4_pIC50"]), parse_number(r["PXR_pEC50"])) if ok else (None, None)
        ic50, ec50 = uM_from_p(p_ic), uM_from_p(p_ec)
        for given, computed, label in ((parse_number(r["CYP3A4_IC50_uM"]), ic50, "IC50"),
                                       (parse_number(r["PXR_EC50_uM"]), ec50, "EC50")):
            if ok and computed is not None and not _close(given, computed, 1e-9):
                raise ReportInputError(f"{n}: saved {label} differs from 10**(6 - p)")
        seeds = {s: parse_number(r[f"PXR_screen_log2fc_seed{s}"]) if ok else None for s in SEEDS}
        mean = parse_number(r["PXR_screen_log2fc_mean3"]) if ok else None
        rows = [scenario_row(x, ic50) for x in by_drug.get(n, [])]
        drugs[n] = {
            "name": n, "display_name": d["display_name"],
            "identity": {"pubchem_cid": d["pubchem_cid"], "representation": d["representation"],
                         "n_structures": len(d["weights"]), "stereo_status": d["stereo_status"]},
            "saved_run_status": r["status"],
            "cyp3a4": {
                "status": "ok" if ic50 is not None else "unavailable",
                "pIC50": p_ic, "ic50_uM": ic50,
                "scenarios": rows,
                "exposure": {"status": status[n]["status"], "reason": status[n]["reason"],
                             "available": bool(rows), "unavailable_label": None if rows else UNAVAILABLE_SCENARIO},
                "scenario_note": SCENARIO_NOTE,
            },
            "pxr": {
                "status": "ok" if ec50 is not None else "unavailable",
                "pEC50": p_ec, "ec50_uM": ec50, "pEC50_aux_off": parse_number(r["PXR_pEC50_aux_off"]) if ok else None,
                "screen": {"seeds": seeds, "mean": mean, "rule": pxr_rule(mean)},
            },
            "profile": interaction_profile(pxr_rule(mean)["state"], rows, PROFILE_QUALIFIERS.get(n, (None,))[0]),
            "other_model_values": {
                "CYP1A2_pIC50": parse_number(r["CYP1A2_pIC50"]) if ok else None,
                "CYP2C9_pIC50": parse_number(r["CYP2C9_pIC50"]) if ok else None,
                "CYP2D6_pIC50": parse_number(r["CYP2D6_pIC50"]) if ok else None,
                "CYP3A4_screen_log2fc": parse_number(r["CYP3A4_screen_log2fc"]) if ok else None,
            },
        }
    n_hit = sum(1 for v in drugs.values() if v["pxr"]["screen"]["rule"]["state"] == "hit")
    meta = {
        "source": "saved panel run", "run_date": cfg["run_date"], "fresh_run": False,
        "note": "Values shown come from the saved output of the live backend on " + cfg["run_date"] + ", not from a new run.",
        "files": {"predictions": _rel(cfg["predictions"]),
                  "predictions_sha256": cfg["predictions_sha256"],
                  "scenarios": _rel(cfg["scenarios"]),
                  "scenarios_sha256": cfg["scenarios_sha256"],
                  "status": _rel(cfg["status"]), "status_sha256": cfg["status_sha256"]},
        "reference_ratio": cfg["reference_ratio"], "pxr_rule_threshold": cfg["pxr_rule_threshold"],
        "pxr_rule_hits_in_panel": n_hit, "n_drugs": len(drugs),
        "n_drugs_with_scenarios": sum(1 for v in drugs.values() if v["cyp3a4"]["scenarios"]),
        "pxr_rule_evidence": PXR_RULE_EVIDENCE,
        "scenario_note": SCENARIO_NOTE,
        "no_interpretation": "The two arms are reported separately: no cancellation, combined category, risk rating or "
                             "reassurance. No confidence intervals are inferred from source ranges or seed spread.",
    }
    return {"drugs": drugs, "meta": meta}


def dumps(report: dict) -> str:
    return json.dumps(report, allow_nan=False)
