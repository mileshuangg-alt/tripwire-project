"""Per-drug verdicts and pair verdicts for the results card, built directly from the heads and the static equations.

Nothing here is a model and nothing here reads the old INHIBITOR/INDUCER/MIXED/SILENT profile (D033/D035 do not authorize
using those states as a trigger). Inputs are the saved panel report (3A4 pIC50 -> IC50) and the saved panel heads (3A4/2D6 TDI
probability, PXR-005 pEC50 and Emax); see panel_report.py and panel_heads.py. Demo translation layer, not clinical validation.

Documented limitation (inhibition, D049): inhibition flags run at a fixed concentration ([I] = REFERENCE_CONC_UM) with fm = 1 and uncalibrated
exposure-multiple tiers; a label-anchored freeze cycle is planned. Against FDA's CYP3A labels this under-calls and misses several inhibitors
(see tests/test_fda_label_comparison.py).

Equations (declared concentration [I] = REFERENCE_CONC_UM for every drug):
  Reversible inhibition leg (Cheng-Prusoff with [S] = Km, so Ki = IC50 / 2):  rev = 1 / (1 + [I] / Ki),  IC50 uM = 10**(6 - pIC50).
  Induction response (D041: PXR-005 Emax is a log2 fold change, used as 2**Emax):  resp = (2**Emax - 1) * [I] / (EC50 + [I]),
      EC50 uM = 10**(6 - pEC50);  induction leg = 1 + resp.
  Victim exposure multiple (AUCR):  1 / (fm * pathway + (1 - fm)),  pathway = rev * induction leg,  fm = CYP3A4 fraction metabolized.

Induction route (D042, D044, D045): INDUCTION_MODE "relative_score" reports induction only as a score relative to the reference
inducer (rifampin = 100 percent), with resp evaluated at each drug's frozen unbound Cmax (route 2); the only induction tier is
strong (score at or above the lowest FDA strong index inducer's score). It computes NO AUC ratio from induction, so the multiple uses the inhibition leg only. "calibrated_auc"
(route 1: induction leg scaled by an empirical factor d fit on clinical inducers outside the panel) is wired but disabled until
D_FACTOR is frozen; selecting it without a frozen D_FACTOR raises.

Every number here is a freeze held in a named constant; none is tuned in code.
"""
import math

from . import config

# ---- frozen by the project owner
TDI_THRESHOLD = config.TDI_THRESHOLD              # 150-member mean 3A4 TDI probability; at or above routes to the TDI card (D040)

# ---- declared conditions
REFERENCE_CONC_UM = 1.0                           # [I] for every drug, declared
REFERENCE_INDUCER = "rifampin"                    # induction is reported relative to this panel drug
REFERENCE_FM = 1.0                                # single-drug card: exposure multiple for a substrate fully cleared by CYP3A4

# ---- FROZEN 2026-12-11 (D050): exposure-multiple tiers; working values, not calibrated against clinical data
TIER_HIGH_AT_OR_ABOVE, TIER_HIGH_AT_OR_BELOW = 5.0, 0.2
TIER_MODERATE_AT_OR_ABOVE, TIER_MODERATE_AT_OR_BELOW = 2.0, 0.5
NO_MEANINGFUL_DDI_LOW, NO_MEANINGFUL_DDI_HIGH = 0.8, 1.25    # 0.8 to 1.25 inclusive reads "no meaningful DDI"

# ---- induction tier RULE (frozen 2026-12-11, D045): the strong-tier edge is the lowest induction score among the FDA-classified
# strong CYP3A index inducers (config.FDA_STRONG_CYP3A_INDEX_INDUCERS). It is computed from the scores and the anchor, never set as a number
# and never from the gap between panel drugs. At or above the edge: strong induction flag. Below: no induction flag; moderate and weak
# tiers stay unset until route 1 calibration maps scores to FDA's AUC-decrease definitions.

# ---- induction route switch (D042)
INDUCTION_MODE = "relative_score"                 # or "calibrated_auc" (route 1, needs D_FACTOR)
D_FACTOR = None                                   # empirical induction scaling factor; unfrozen

TDI_LINE_ONE = "Irreversible 3A4 inhibitor."
TDI_LINE_TWO = ("Disables the enzyme instead of blocking it. Quantifying it requires kinact, "
                "which isn't predictable with the current data available.")
TDI_2D6_NOTE = "Confidence isn't high."
NO_INTERACTION_TEXT = "NO INTERACTION PREDICTED"
SEVERITY = {"NO MEANINGFUL DDI": 0, "LOW": 1, "MODERATE": 2, "HIGH": 3, "HIGH RISK": 4}


def ec50_uM(p):
    return 10.0 ** (6.0 - p)


def ki_uM(pic50):
    return ec50_uM(pic50) / 2.0                    # Cheng-Prusoff, [S] = Km


def reversible_leg(conc_uM, ki):
    return 1.0 / (1.0 + conc_uM / ki)


def induction_response(emax_log2, pec50, conc_uM):
    ec = ec50_uM(pec50)
    return (2.0 ** emax_log2 - 1.0) * conc_uM / (ec + conc_uM)


def induction_leg(emax_log2, pec50, conc_uM, d=None):
    """1 + d * response. Route 1 only; d must be a frozen number."""
    if d is None:
        raise ValueError("D_FACTOR is not frozen; the calibrated induction leg is disabled.")
    return 1.0 + d * induction_response(emax_log2, pec50, conc_uM)


def aucr(fm, pathway_multiplier):
    return 1.0 / (fm * pathway_multiplier + (1.0 - fm))


def multiple_tier(m):
    """Badge for an exposure multiple, from the named boundaries."""
    if NO_MEANINGFUL_DDI_LOW <= m <= NO_MEANINGFUL_DDI_HIGH:
        return "NO MEANINGFUL DDI"
    if m >= TIER_HIGH_AT_OR_ABOVE or m <= TIER_HIGH_AT_OR_BELOW:
        return "HIGH"
    if m >= TIER_MODERATE_AT_OR_ABOVE or m <= TIER_MODERATE_AT_OR_BELOW:
        return "MODERATE"
    return "LOW"


INHIBITION_LIMITATION = ("Inhibition flags run at a fixed concentration with fm=1 and uncalibrated tiers; "
                         "a label-anchored freeze cycle is planned.")


def strong_edge(scores: dict) -> float:
    """Lowest score among the FDA strong CYP3A index inducers (computed from the scores; rifampin anchors at 1.0)."""
    return min(scores[n] for n in config.FDA_STRONG_CYP3A_INDEX_INDUCERS)


def induction_tier(score, edge):
    return "HIGH" if score >= edge else None          # strong tier only; no moderate or weak tiers


def _fmt_multiple(m):
    return f"{m:.2f}x" if m < 10 else f"{m:.1f}x"


def _num(v):
    return None if v is None else float(v)


def drug_verdict(name, rep, head, induction, conc_uM=None):
    """One drug's card content. rep = saved panel report entry; head = saved heads row; induction = this drug's route 2 score
    block ({"unbound_uM", "response", "score", "edge"}). Inhibition stays at the declared concentration."""
    conc = REFERENCE_CONC_UM if conc_uM is None else conc_uM
    p_tdi = head["TDI_CYP3A4_prob_mean150"]
    p_tdi_2d6 = head["TDI_CYP2D6_prob_mean150"]
    pec50, emax = head["PXR005_pEC50"], head["PXR005_Emax_log2fc"]
    fold = 2.0 ** emax
    resp, rel, edge = induction["response"], induction["score"], induction["edge"]
    c3 = rep["cyp"]["CYP3A4"]
    ic50 = c3.get("ic50_uM")
    ki = None if ic50 is None else ic50 / 2.0
    rev = None if ki is None else reversible_leg(conc, ki)
    multiple = None if rev is None else aucr(REFERENCE_FM, rev)
    rows = {
        "tdi_3a4_probability": p_tdi, "pxr_pec50": pec50, "pxr_emax_log2fc": emax, "pxr_emax_fold": fold,
        "tdi_2d6": {"label": "CYP2D6 TDI", "probability": p_tdi_2d6, "note": TDI_2D6_NOTE},
    }
    details = {
        "conc_uM": conc, "tdi_3a4_member_sd": head["TDI_CYP3A4_prob_member_sd"],
        "tdi_2d6_member_sd": head["TDI_CYP2D6_prob_member_sd"], "tdi_threshold": TDI_THRESHOLD,
        "pxr_ec50_uM": ec50_uM(pec50), "pxr_pec50_model_sd": head["PXR005_pEC50_model_sd"],
        "pxr_emax_model_sd": head["PXR005_Emax_model_sd"], "induction_response": resp,
        "unbound_cmax_uM": induction["unbound_uM"], "induction_strong_edge": edge,
        "reference_inducer": REFERENCE_INDUCER, "induction_relative_to_reference": rel,
        "cyp3a4_ic50_uM": ic50, "cyp3a4_ki_uM": ki, "reversible_leg": rev, "exposure_multiple_reference_substrate": multiple,
        "reference_fm": REFERENCE_FM, "induction_mode": INDUCTION_MODE,
        "cyp_ic50_uM": {e: rep["cyp"][e].get("ic50_uM") for e in ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4")},
    }
    base = {"name": name, "rows": rows, "details": details, "tdi": bool(p_tdi >= TDI_THRESHOLD)}
    if base["tdi"]:
        return {**base, "verdict": "TDI", "mechanism": "tdi", "badge": "HIGH RISK", "lines": [TDI_LINE_ONE, TDI_LINE_TWO],
                "driver": TDI_LINE_ONE, "number": None, "detail_line": f"TDI {p_tdi:.2f}",
                "signals": {"tdi": True, "inhibition": False, "induction": False}}
    if multiple is None:
        return {**base, "verdict": "UNAVAILABLE", "mechanism": None, "badge": "UNAVAILABLE", "driver":
                "The CYP3A4 inhibition value is missing, so no verdict is shown.", "number": None, "detail_line": None,
                "signals": {"tdi": False, "inhibition": None, "induction": rel >= edge}}
    inhibits = multiple > NO_MEANINGFUL_DDI_HIGH
    induces = rel >= edge
    inh_tier = multiple_tier(multiple) if inhibits else "NO MEANINGFUL DDI"
    ind_tier = induction_tier(rel, edge) if induces else "NO MEANINGFUL DDI"
    nm = name.capitalize()
    sig3 = lambda x: f"{x:,.0f}" if x >= 100 else f"{x:.3g}"
    block = f"{nm} blocks CYP3A4 (IC50 {sig3(ic50)} \u00b5M)"
    activate = f"{nm} activates PXR"
    if inhibits and induces:
        mech, badge = "mixed", max(inh_tier, ind_tier, key=SEVERITY.get)
        driver = (f"{block} and also {activate[len(nm) + 1:]}; the two effects pull in opposite directions "
                  "and are not netted here.")
        number = {"label": "exposure multiple (inhibition only)", "text": _fmt_multiple(multiple), "value": multiple}
    elif inhibits:
        mech, badge = "inhibition", inh_tier
        driver = f"{block}, which would raise exposure of drugs that enzyme clears about {multiple:.2f}-fold at {sig3(conc)} \u00b5M."
        number = {"label": "exposure multiple", "text": _fmt_multiple(multiple), "value": multiple}
    elif induces:
        mech, badge = "induction", ind_tier
        if name == REFERENCE_INDUCER:
            driver = (f"{activate}; it is the reference inducer here, switching on more CYP3A4 and lowering exposure "
                      "of drugs that enzyme clears.")
            number = {"label": "induction (reference inducer)", "text": "100% of itself", "value": rel}
        else:
            driver = (f"{activate}, which would switch on more CYP3A4 and lower exposure of drugs it clears, "
                      f"reaching {rel * 100:.0f}% of {REFERENCE_INDUCER}'s response at its unbound Cmax.")
            number = {"label": f"induction vs {REFERENCE_INDUCER}", "text": f"{rel * 100:.0f}% of {REFERENCE_INDUCER}", "value": rel}
    else:
        mech, badge = None, "NO MEANINGFUL DDI"
        driver = (f"{nm} shows no meaningful CYP3A4 inhibition (IC50 {sig3(ic50)} \u00b5M) or PXR activation "
                  f"at {sig3(conc)} \u00b5M.")
        number = {"label": "exposure multiple", "text": _fmt_multiple(multiple), "value": multiple}
    return {**base, "verdict": "DDI", "mechanism": mech, "badge": badge, "driver": driver, "number": number,
            "detail_line": None, "signals": {"tdi": False, "inhibition": inhibits, "induction": induces},
            "induction_tier": ind_tier if induces else None, "inhibition_tier": inh_tier if inhibits else None}


def induction_blocks(heads: dict, pk: dict) -> dict:
    """Route 2 (D044): induction response at each drug's frozen unbound Cmax, relative to the rifampin anchor, plus the strong edge (D045)."""
    resp = {n: induction_response(h["PXR005_Emax_log2fc"], h["PXR005_pEC50"], pk[n]["unbound_uM"]) for n, h in heads.items()}
    anchor = resp[REFERENCE_INDUCER]
    score = {n: r / anchor for n, r in resp.items()}
    edge = strong_edge(score)
    return {n: {"unbound_uM": pk[n]["unbound_uM"], "response": resp[n], "score": score[n], "edge": edge} for n in heads}


UNAVAILABLE = "unavailable"


def _ext_entry(scores, name):
    """Per-drug saved hERG or P-gp substrate entry. None = feature not supplied; {"state": "unavailable"} = supplied but its saved
    scores could not be loaded (never read as a negative call)."""
    if scores is None:
        return None
    if scores == UNAVAILABLE:
        return {"state": "unavailable"}
    v = scores[name]
    return {"state": "ok", "flag": v["flag"], "p_mean": v["p_mean"], "cutoff": v["cutoff"]}


def build_all(report: dict, heads: dict, pk: dict, pgp: dict = None, herg=None, pgpsub=None) -> dict:
    """{"drugs": {name: drug_verdict}, "meta": {...}} for the whole panel. pgp = saved P-gp inhibition scores (panel_pgp.load), or None.
    herg, pgpsub = saved hERG and P-gp substrate scores (panel_ext.load_*), None when not supplied, or UNAVAILABLE when they failed to load."""
    ind = induction_blocks(heads, pk)
    drugs = {n: drug_verdict(n, report["drugs"][n], heads[n], ind[n]) for n in report["drugs"]}
    for n in drugs:
        drugs[n]["pgp"] = None if pgp is None else {"flag": pgp[n]["flag"], "p_mean": pgp[n]["p_mean"],
                                                    "threshold": pgp[n]["threshold"]}
        drugs[n]["herg"] = _ext_entry(herg, n)
        drugs[n]["pgpsub"] = _ext_entry(pgpsub, n)
    edge = ind[REFERENCE_INDUCER]["edge"]
    meta = {
        "conc_uM": REFERENCE_CONC_UM, "tdi_threshold": TDI_THRESHOLD, "induction_mode": INDUCTION_MODE,
        "reference_inducer": REFERENCE_INDUCER, "reference_fm": REFERENCE_FM,
        "induction_strong_edge": edge,
        "inhibition_limitation": INHIBITION_LIMITATION,
        "induction_edge_rule": "lowest score among " + ", ".join(config.FDA_STRONG_CYP3A_INDEX_INDUCERS),
        "induction_ranking": sorted(((n, ind[n]["score"]) for n in ind), key=lambda t: -t[1]),
        "tiers_frozen": {
            "exposure_multiple": {"high_at_or_above": TIER_HIGH_AT_OR_ABOVE, "high_at_or_below": TIER_HIGH_AT_OR_BELOW,
                                  "moderate_at_or_above": TIER_MODERATE_AT_OR_ABOVE, "moderate_at_or_below": TIER_MODERATE_AT_OR_BELOW,
                                  "no_meaningful_ddi": [NO_MEANINGFUL_DDI_LOW, NO_MEANINGFUL_DDI_HIGH]}},
        "fm_frozen": {n: v["fm"] is not None for n, v in config.FM_CYP3A4.items()},
        "pgp": None if pgp is None else {"threshold": next(iter(pgp.values()))["threshold"],
                                         "flagged": sorted(n for n, v in pgp.items() if v["flag"]), "limitation": PGP_LIMITATION},
        "herg": _ext_meta(herg, HERG_LIMITATION), "pgpsub": _ext_meta(pgpsub, PGPSUB_LIMITATION),
    }
    return {"drugs": drugs, "meta": meta}


# ------------------------------------------------------------------------------------------ pair logic
def _name(n):
    return n.capitalize()


def _poss(n):
    return _name(n) + "'s"


def _degree(badge):
    return DEGREE.get(badge, "Weakly")


DEGREE = {"HIGH RISK": "Strongly", "HIGH": "Strongly", "MODERATE": "Moderately", "LOW": "Weakly"}
MECH_INHIBITION = "inhibiting CYP3A4-mediated metabolism"
MECH_TDI = "irreversibly inactivating CYP3A4"
MECH_INDUCTION = "activating PXR and upregulating CYP3A4 expression"


def _trail_inhibition(P):
    return f"The effect scales with {P} concentration and reverses as {P} clears."


def _trail_tdi(P):
    return f"The effect persists after {P} clears until new enzyme is synthesized."


def _trail_induction(P):
    return f"The effect develops over several days after {P} is started and outlasts {P} for one to two weeks after it is stopped."


# ---- P-gp inhibition flag line (D056): one fixed-qualifier line, perpetrator direction only, outside the direction logic, the badge,
# the exposure multiple and the composite line. It carries no number; the victim's P-gp substrate status is not known here.
PGP_LINE = "Possibly raises {Vp} exposure if it is a P-gp substrate, by inhibiting P-glycoprotein."
PGP_LIMITATION = ("P-gp flag: a frozen LightGBM head (arm C, mean of 75 members) on the 600-dimensional encoder embedding, trained on "
                  "Broccatelli P-gp inhibitor labels; it does not separate inhibitors from substrates, so a flagged drug may be a "
                  "P-gp substrate that does not inhibit it.")


PGP_TITLE = "Possible P-gp interaction"
HERG_TITLE = "Possible hERG liability"
PGP_INTERACTION_LINE = (PGP_TITLE + ": {P} may inhibit intestinal P-gp, reducing efflux of {V} back into the gut lumen "
                        "and potentially increasing {Vp} oral bioavailability and systemic exposure.")
PGPSUB_LIMITATION = ("P-gp substrate call: a frozen LightGBM head (arm C, mean of 75 members) on the 600-dimensional encoder embedding, "
                     "trained on Esposito 2020 efflux-ratio labels. On its one descriptive holdout scoring (prevalence 0.61) precision was "
                     "0.80 and recall 0.87. The note needs a predicted inhibitor on one side and a predicted substrate on the other; "
                     "both are predictions, and the note adds no exposure number and changes no verdict.")
HERG_LINE = (HERG_TITLE + ": {P} is predicted to raise {Vl} exposure, which could amplify {Vp} predicted block of the "
             "hERG potassium channel. Blocking hERG can prolong the QT interval and increase the risk of dangerous heart rhythms.")
HERG_UNAVAILABLE_LINE = "hERG liability result unavailable for {V}; this is not a negative result."
HERG_LIMITATION = ("hERG call: a frozen LightGBM head (rung 3, mean of 75 members) on the 600-dimensional encoder embedding, trained "
                   "on Karim et al. blocker labels (IC50 under 10 uM). Precision depends on prevalence: 0.88 on the internal holdout "
                   "(prevalence 0.54) but 0.15 on a low-prevalence external set (prevalence 0.05). The note shows only when the "
                   "affected drug's predicted exposure rises; its absence does not mean the drug is safe, and it changes no "
                   "exposure estimate or verdict.")


def _ext_meta(scores, limitation):
    if scores is None:
        return None
    if scores == UNAVAILABLE:
        return {"state": "unavailable", "limitation": limitation}
    return {"state": "ok", "cutoff": next(iter(scores.values()))["cutoff"], "flagged": sorted(n for n, v in scores.items() if v["flag"]),
            "limitation": limitation}


def _pgp_flag(perp: dict, victim: str, victim_drug: dict = None):
    """P-gp note on the perpetrator's flag. With the victim's saved substrate call available the note needs a predicted inhibitor
    (perpetrator) and a predicted substrate (victim); a predicted non-substrate gives no note. With no substrate call (not supplied or
    unavailable, never read as negative) the earlier conditional D056 line stays."""
    g = perp.get("pgp")
    if not g or not g["flag"]:
        return None
    P, Vp = _name(perp["name"]), _poss(victim)
    sub = (victim_drug or {}).get("pgpsub")
    if sub and sub["state"] == "ok":
        if not sub["flag"]:
            return None
        line = PGP_INTERACTION_LINE.format(P=P, V=_name(victim), Vp=Vp)
        return {"line": line, "title": PGP_TITLE, "body": line[len(PGP_TITLE) + 2:], "trail": None, "text": line, "threshold": g["threshold"],
                "kind": "interaction", "substrate_cutoff": sub["cutoff"]}
    line = PGP_LINE.format(Vp=Vp)
    return {"line": line, "trail": _trail_inhibition(P), "text": f"{line} {_trail_inhibition(P)}", "threshold": g["threshold"],
            "kind": "conditional"}


def _herg_note(effect: dict, victim_drug: dict):
    """hERG note on the perpetrator's flag, about the affected drug. Only when the existing estimate predicts the affected drug's
    exposure to rise; it changes nothing in the estimate, badge or composite. An unavailable result is stated as unavailable."""
    h = victim_drug.get("herg")
    if h is None or effect["direction"] not in ("raises", "both"):
        return None
    P, V = _name(effect["perpetrator"]), _name(effect["victim"])
    if h["state"] != "ok":
        line = HERG_UNAVAILABLE_LINE.format(V=V)
        return {"state": "unavailable", "line": line, "text": line}
    if not h["flag"]:
        return None
    line = HERG_LINE.format(P=P, Vl=V.lower(), Vp=_poss(effect["victim"]).lower())
    return {"state": "flagged", "line": line, "title": HERG_TITLE, "body": line[len(HERG_TITLE) + 2:], "text": line, "cutoff": h["cutoff"]}


def _trail_mixed(P):
    return (f"Inhibition acts within the first doses of {P} and induction builds over several days, "
            "so the net effect shifts with the duration of dosing.")


def exposure_bound(perp, victim, conc_uM):
    """Worst-case bound for a reversible CYP3A4 inhibition flag: X = 1 + [I]/Ki at the declared concentration, Ki = IC50/2 (shown Ki)."""
    ki = perp["details"]["cyp3a4_ki_uM"]
    x = 1.0 + conc_uM / ki
    return {"value": x, "conc_uM": conc_uM, "ki_uM": ki, "text": f"by at most {_fmt_multiple(x)}"}


def _bound_clause(out):
    """", by at most Xx" folded into the inhibition flag sentence (worst case at the declared concentration), or nothing."""
    b = out["exposure_bound"]
    return f", {b['text']}" if b else ""


def _perpetrator_effect(perp, victim, victim_fm, conc_uM, victim_entry=None):
    """What the perpetrator does to this victim (perpetrator direction only): badge, one sentence naming both drugs, number."""
    d = perp["details"]
    P, V, Vp = _name(perp["name"]), _name(victim), _poss(victim)
    out = {"perpetrator": perp["name"], "victim": victim, "mechanism": perp["mechanism"], "perpetrator_badge": perp["badge"],
           "victim_fm": victim_fm, "direction": None, "note": None, "exposure_bound": None}
    if victim_entry and victim_entry.get("cyp3a4_cleared") is False:
        # every effect modelled here acts through CYP3A4; a victim cleared elsewhere is not affected by it (no number is shown)
        return {**out, "direction": "none", "badge": "NO MEANINGFUL DDI", "number": None,
                "body": f"No meaningful effect on {victim} expected: {victim} is cleared by "
                        f"{victim_entry.get('cleared_by', 'another route')}, not CYP3A4."}
    if perp["verdict"] == "TDI":
        return {**out, "direction": "raises", "badge": "HIGH RISK", "number": None,
                "body": f"{DEGREE['HIGH RISK']} raises {Vp} exposure by {MECH_TDI}. {_trail_tdi(P)}",
                "note": "Irreversible inhibition is not quantified, so no exposure multiple is shown."}
    if INDUCTION_MODE == "calibrated_auc" and perp["signals"]["induction"]:
        induction_leg(perp["rows"]["pxr_emax_log2fc"], perp["rows"]["pxr_pec50"], conc_uM, D_FACTOR)   # route 1: raises until D_FACTOR is frozen
    rel = d["induction_relative_to_reference"]
    ref = REFERENCE_INDUCER
    inh = ind = None
    if perp["signals"]["inhibition"]:
        if victim_fm is None:
            m = d["exposure_multiple_reference_substrate"]
            inh = {"badge": perp["inhibition_tier"], "value": m, "bound": True,
                   "text": f"by at most {_fmt_multiple(m)}"}
        else:
            m = aucr(victim_fm, d["reversible_leg"])
            inh = {"badge": multiple_tier(m), "value": m, "bound": False, "text": _fmt_multiple(m)}
    if perp["signals"]["induction"]:
        pct = f"{rel * 100:.0f}% of the reference induction response (rifampin itself)" if perp["name"] == ref \
            else f"{rel * 100:.0f}% of {ref}'s induction response"
        ind = {"badge": perp["induction_tier"], "value": rel, "text": pct}
    if inh:
        out["exposure_bound"] = exposure_bound(perp, victim, conc_uM)
    if inh and ind:
        return {**out, "direction": "both", "badge": max(inh["badge"], ind["badge"], key=SEVERITY.get),
                "number": {"label": "exposure multiple (inhibition only)", "text": inh["text"], "value": inh["value"]},
                "body": f"{_degree(max(inh['badge'], ind['badge'], key=SEVERITY.get))} raises {Vp} exposure by {MECH_INHIBITION}"
                        f"{_bound_clause(out)} and also lowers it by {MECH_INDUCTION}. {_trail_mixed(P)}",
                "note": "Induction is reported as a relative score and not netted into the multiple."}
    if inh:
        return {**out, "direction": "raises", "badge": inh["badge"],
                "number": {"label": "exposure multiple", "text": inh["text"], "value": inh["value"]},
                "body": f"{_degree(inh['badge'])} raises {Vp} exposure by {MECH_INHIBITION}{_bound_clause(out)}. {_trail_inhibition(P)}",
                "note": None if not inh["bound"] else "The victim's CYP3A4 fm is not frozen yet, so the exposure multiple is an upper bound."}
    if ind:
        return {**out, "direction": "lowers", "badge": ind["badge"],
                "number": {"label": f"induction vs {ref}", "text": ind["text"], "value": ind["value"]},
                "body": f"{_degree(ind['badge'])} lowers {Vp} exposure by {MECH_INDUCTION}. {_trail_induction(P)}",
                "note": "No exposure multiple is computed from induction."}
    return {**out, "direction": "none", "badge": "NO MEANINGFUL DDI", "number": None,
            "body": f"No meaningful effect on {victim} expected: no CYP3A4 inhibition or PXR activation predicted."}


def _victim_phrase(e):
    """The victim-side reading of one perpetrator effect, for the centre line only."""
    P, Vp = _name(e["perpetrator"]), _poss(e["victim"])
    n = e["number"]
    detail = n["text"] if n and n["label"] == "exposure multiple" and not n["text"].startswith("by at most") else None
    tag = e["badge"] if not detail else f"{e['badge']}, {detail}"
    word = {"raises": "raised", "lowers": "lowered", "both": "raised and lowered (not netted)"}[e["direction"]]
    return f"{Vp} exposure {word} by {P} ({tag})"


def composite_line(a: str, b: str, flags: dict) -> str:
    """The one place the victim-side reading of the pair appears (the centre header), driven by the two perpetrator directions.

    Same direction on both drugs -> one combined verdict; opposing (or mixed) directions -> a two-clause verdict; one direction
    only -> a one-way verdict. A direction of "none" (no signal, or a victim not cleared by CYP3A4) is not a direction."""
    verb = {"raises": "raises", "lowers": "lowers", "both": "raises and lowers"}
    mech = {"raises": "CYP3A4 inhibition", "lowers": "PXR induction", "both": "CYP3A4 inhibition and PXR induction"}
    active = [(p, flags[p]) for p in (a, b) if flags[p]["direction"] != "none"]
    if len(active) == 2 and active[0][1]["direction"] == active[1][1]["direction"] != "both":
        d = active[0][1]["direction"]
        return f"Mutual {mech[d]}: each drug {verb[d]} the other's exposure."
    clauses = []
    for p, e in active:
        v = e["victim"]
        clauses.append(f"{_name(p)} {verb[e['direction']]} {_poss(v)} exposure by {mech[e['direction']]}"
                       + (" (not netted)" if e["direction"] == "both" else ""))
    if len(active) == 2:
        return "; ".join(clauses) + "."
    p, e = active[0]
    return f"One-way {mech[e['direction']]}: {_name(p)} {verb[e['direction']]} {_poss(e['victim'])} exposure."


def pair_verdict(verdicts: dict, a: str, b: str, fm_table: dict = None, conc_uM=None) -> dict:
    """One flag per drug (that drug acting on the other) and one composite line for the centre header."""
    fm_table = config.FM_CYP3A4 if fm_table is None else fm_table
    conc = REFERENCE_CONC_UM if conc_uM is None else conc_uM
    drugs = {a: verdicts["drugs"][a], b: verdicts["drugs"][b]}
    if any(v["verdict"] == "UNAVAILABLE" for v in drugs.values()):
        msg = "A required value is missing for one of the drugs, so no pair verdict is shown."
        return {"drugs": [a, b], "state": "unavailable", "directional": [], "flags": {}, "text": msg, "composite": msg}
    flags = {}
    for perp, victim in ((a, b), (b, a)):
        entry = fm_table.get(victim) or {}
        flags[perp] = _perpetrator_effect(drugs[perp], victim, entry.get("fm"), conc, entry)
        flags[perp]["pgp"] = _pgp_flag(drugs[perp], victim, drugs[victim])
        flags[perp]["herg"] = _herg_note(flags[perp], drugs[victim])
    directional = [e for e in flags.values() if e["direction"] != "none"]
    if not directional:
        return {"drugs": [a, b], "state": "none", "directional": [], "flags": flags, "text": NO_INTERACTION_TEXT,
                "composite": NO_INTERACTION_TEXT}
    phrases = [_victim_phrase(e) for e in directional]
    text = "; ".join(phrases) + "."
    return {"drugs": [a, b], "state": "both" if len(directional) == 2 else "one", "directional": directional,
            "flags": flags, "text": text[0].upper() + text[1:], "composite": composite_line(a, b, flags)}
