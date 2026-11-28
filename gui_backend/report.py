"""Assembles the agreed per-drug report from the worker outputs.

Contract (per drug):
  potency  - CYP1A2, CYP2C9, CYP2D6, CYP3A4 (pIC50, inhibition) and PXR (pEC50, activation, with the
             aux-off five-seed mean as the secondary value)
  screen   - four CYP log2fc outputs and the PXR 8.25 uM log2fc (three seeds and their mean),
             kept separate from potency
  discordance - per-drug predicted interaction profile (opposing-signal review); the explicit "not configured" object until the trigger
               thresholds in config.DISCORDANCE are approved and set
Every value comes from a worker output. A missing output is {"status": "unavailable", "reason": ...};
it is never zero, never a default and never a mock. Potency and screen values are never combined, and
no pair-level interaction value is computed.
"""
import math

import numpy as np

from . import config

CYP_ENZYMES = ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4")
POTENCY_SCALE_NOTE = ("Higher value = lower predicted concentration for half-maximal effect in the "
                      "corresponding assay. This does not by itself indicate clinical risk.")


def unavailable(reason: str) -> dict:
    return {"status": "unavailable", "reason": reason}


def _finite(values) -> bool:
    return all(isinstance(v, (int, float)) and math.isfinite(v) for v in values)


def _wavg(rows, weights):
    return float(np.average(np.asarray(rows, dtype=np.float64), axis=0, weights=weights))


def requests_for(drugs: list) -> tuple:
    """Per-group SMILES lists (drugs concatenated) and each drug's (start, stop) slice."""
    cyp, pxr, slices = [], [], []
    for d in drugs:
        slices.append((len(cyp), len(cyp) + len(d["cyp_smiles"])))
        cyp += d["cyp_smiles"]
        pxr += d["pxr_smiles"]
    return {"cyp_potency": cyp, "pxr_potency": pxr, "screen": list(cyp)}, slices


def _outcome(outcomes: dict, role: str):
    out = outcomes.get(role)
    if out is None:
        return None, f"{role} was not run"
    if not out.get("ok"):
        return None, out.get("error", f"{role} failed")
    return out["result"], None


def discordance_state(screen: dict, cfg: dict = None) -> dict:
    """Per-drug opposing-signal review, from this drug's own screen predictions only.

    Exploratory rule: CYP3A4 screen log2fc <= cyp3a4_screen_max AND PXR 8.25 uM screen log2fc (three-seed
    mean) > pxr_screen_min. It highlights opposing predicted assay signals for review; it does not decide
    which effect wins or predict injury. While either threshold is None it reads "not configured". A
    result that does not meet the rule is never presented as a statement about risk.
    """
    cfg = cfg or config.DISCORDANCE
    name = cfg["name"]
    purpose = ("Highlights opposing predicted CYP3A4-inhibition-related and PXR-activation-related screen "
               "signals for review. It does not say which effect dominates.")
    low, high = cfg["cyp3a4_screen_max"], cfg["pxr_screen_min"]
    if low is None or high is None:
        return {"status": "not_configured", "label": f"{name}: not configured", "purpose": purpose,
                "note": "Trigger thresholds are not yet approved, so no status is evaluated."}
    cyp, pxr = screen.get("CYP3A4", {}), screen.get("PXR_8p25uM", {})
    if cyp.get("status") != "ok" or pxr.get("status") != "ok":
        return {"status": "unavailable", "label": f"{name}: unavailable", "purpose": purpose,
                "reason": "needs both the CYP3A4 screen value and the PXR 8.25 uM screen value"}
    detail = {"cyp3a4_screen_log2fc": cyp["value"], "pxr_8p25uM_screen_log2fc_mean": pxr["mean"],
              "rule": f"CYP3A4 screen <= {low} and PXR 8.25 uM screen > {high}"}
    if cyp["value"] <= low and pxr["mean"] > high:
        return {"status": "review", "label": cfg["triggered_label"], "rule_label": cfg["rule_label"],
                "purpose": purpose, "detail": detail}
    return {"status": "rule_not_met", "label": f"{name}: exploratory rule not met",
            "rule_label": cfg["rule_label"], "purpose": purpose, "detail": detail,
            "note": "This is not a statement about risk."}


def build_drug_report(drug: dict, start: int, stop: int, outcomes: dict, discordance_cfg: dict = None) -> dict:
    weights = drug["weights"]
    potency, screen = {}, {}

    # ---- CYP potency (pIC50, inhibition)
    result, err = _outcome(outcomes, "cyp_potency")
    for k, enzyme in enumerate(CYP_ENZYMES):
        if err:
            potency[enzyme] = unavailable(err)
            continue
        rows = [r[k] for r in result["values"][start:stop]]
        if len(rows) != len(weights) or not _finite(rows):
            potency[enzyme] = unavailable("model returned a missing or non-finite value")
            continue
        potency[enzyme] = {"status": "ok", "value": _wavg(rows, weights), "unit": "pIC50",
                           "kind": "inhibition", "scale_note": POTENCY_SCALE_NOTE}

    # ---- PXR potency (pEC50, activation)
    result, err = _outcome(outcomes, "pxr_potency")
    if err:
        potency["PXR"] = unavailable(err)
    else:
        primary, secondary = result["primary"][start:stop], result["secondary"][start:stop]
        if len(primary) != len(weights) or not _finite(primary) or not _finite(secondary):
            potency["PXR"] = unavailable("model returned a missing or non-finite value")
        else:
            potency["PXR"] = {
                "status": "ok", "value": _wavg(primary, weights), "unit": "pEC50", "kind": "activation",
                "secondary_aux_off_value": _wavg(secondary, weights), "scale_note": POTENCY_SCALE_NOTE,
                "note": "Measures predicted activation in the assay; not the size of downstream enzyme induction.",
            }

    # ---- screen predictions (native log2fc), separate from potency
    result, err = _outcome(outcomes, "screen")
    for k, enzyme in enumerate(CYP_ENZYMES):
        if err:
            screen[enzyme] = unavailable(err)
            continue
        rows = [r[k] for r in result["cyp"][start:stop]]
        if len(rows) != len(weights) or not _finite(rows):
            screen[enzyme] = unavailable("model returned a missing or non-finite value")
            continue
        screen[enzyme] = {"status": "ok", "value": _wavg(rows, weights), "unit": "log2fc"}
    if err:
        screen["PXR_8p25uM"] = unavailable(err)
    else:
        seed_rows = result["pxr_seeds"][start:stop]
        means = result["pxr_mean"][start:stop]
        if len(seed_rows) != len(weights) or not _finite(means) or not all(_finite(r) for r in seed_rows):
            screen["PXR_8p25uM"] = unavailable("model returned a missing or non-finite value")
        else:
            seeds = {str(sid): _wavg([r[i] for r in seed_rows], weights)
                     for i, sid in enumerate(result["pxr_seed_ids"])}
            screen["PXR_8p25uM"] = {"status": "ok", "unit": "log2fc", "seeds": seeds,
                                    "mean": _wavg(means, weights)}

    return {
        "name": drug["name"], "display_name": drug["display_name"],
        "identity": {"pubchem_cid": drug["pubchem_cid"], "chemical_form": drug["chemical_form"],
                     "stereo_status": drug["stereo_status"], "representation": drug["representation"],
                     "n_structures": len(weights)},
        "potency": potency,
        "screen": screen,
        "discordance": discordance_state(screen, discordance_cfg),
    }


def build_report(drugs: list, slices: list, outcomes: dict, discordance_cfg: dict = None) -> list:
    return [build_drug_report(d, s, e, outcomes, discordance_cfg) for d, (s, e) in zip(drugs, slices)]
