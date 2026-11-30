"""Tests for the two-arm saved-run report (no model is run; real saved files plus controlled variants)."""
import copy
import csv
import json
import math
import shutil
import sys
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path
import threading

import pytest

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402
from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import panel_report as pr  # noqa: E402
from gui_backend import server as server_mod  # noqa: E402

PANEL = panel_mod.load_panel()
REPORT = pr.load(PANEL)
SC = config.PANEL_REPORT["scenarios"]
SAVED = config.PANEL_REPORT["predictions"]


def _variant(tmp_path, scen_edit=None, pred_edit=None, status_edit=None):
    """Copy the three inputs, edit them, and return a cfg whose hashes are re-pinned (hash checks are tested apart)."""
    cfg = dict(config.PANEL_REPORT)
    for key, edit in (("scenarios", scen_edit), ("predictions", pred_edit), ("status", status_edit)):
        src = Path(cfg[key])
        rows = list(csv.DictReader(open(src, newline="")))
        fields = list(rows[0].keys())
        if edit:
            edited = copy.deepcopy(rows)
            edit(edited)                       # edits mutate in place
            rows = edited
        dst = tmp_path / (key + ".csv")
        with open(dst, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        cfg[key] = dst
        cfg[key + "_sha256"] = pr._sha256(dst)
    return cfg


# ------------------------------------------------------------------------------ the saved panel
def test_all_fifteen_drugs_present_in_panel_order():
    assert list(REPORT["drugs"]) == panel_mod.PANEL_ORDER and len(REPORT["drugs"]) == 15


def test_fixed_rule_flags_exactly_verapamil_rifampin_ritonavir():
    hits = sorted(n for n, d in REPORT["drugs"].items() if d["pxr"]["screen"]["rule"]["state"] == "hit")
    assert hits == ["rifampin", "ritonavir", "verapamil"] and REPORT["meta"]["pxr_rule_hits_in_panel"] == 3
    for n, d in REPORT["drugs"].items():
        rule = d["pxr"]["screen"]["rule"]
        assert rule["label"] == (pr.HIT_LABEL if n in hits else pr.NO_HIT_LABEL)


def test_five_drugs_have_scenarios_eleven_rows_ten_unavailable():
    with_s = {n: len(d["cyp3a4"]["scenarios"]) for n, d in REPORT["drugs"].items() if d["cyp3a4"]["scenarios"]}
    assert with_s == {"fluvoxamine": 3, "fluconazole": 3, "itraconazole": 3, "paroxetine": 1, "ritonavir": 1}
    assert sum(with_s.values()) == 11
    gaps = [d for d in REPORT["drugs"].values() if not d["cyp3a4"]["scenarios"]]
    assert len(gaps) == 10
    assert all(d["cyp3a4"]["exposure"]["unavailable_label"] == "Exposure scenario unavailable." for d in gaps)
    assert all(d["cyp3a4"]["status"] == "ok" for d in gaps)          # model results still present


def test_micromolar_conversions_match_saved_values():
    for n, d in REPORT["drugs"].items():
        assert d["cyp3a4"]["ic50_uM"] == pytest.approx(10 ** (6 - d["cyp3a4"]["pIC50"]), rel=1e-12)
        assert d["pxr"]["ec50_uM"] == pytest.approx(10 ** (6 - d["pxr"]["pEC50"]), rel=1e-12)
    assert REPORT["drugs"]["rifampin"]["pxr"]["ec50_uM"] == pytest.approx(0.513, abs=0.001)
    assert REPORT["drugs"]["itraconazole"]["cyp3a4"]["ic50_uM"] == pytest.approx(1.70, abs=0.01)


def test_regimen_rows_are_separate_and_never_collapsed_to_one():
    flu = REPORT["drugs"]["fluvoxamine"]["cyp3a4"]["scenarios"]
    assert [s["regimen"].split(" x")[0] for s in flu] == ["100 mg/day", "200 mg/day", "300 mg/day"]
    ratios = [s["ratio_low"] for s in flu]
    assert ratios == sorted(ratios) and len(set(ratios)) == 3
    assert [s["regimen"][:10] for s in REPORT["drugs"]["fluconazole"]["cyp3a4"]["scenarios"]] == \
        ["100 mg qd ", "200 mg qd ", "400 mg qd "]


def test_ratio_arithmetic_and_ranges():
    par = REPORT["drugs"]["paroxetine"]["cyp3a4"]
    s = par["scenarios"][0]
    total = 61.7 * 0.001 * 1000 / 329.4
    assert s["cmax_total_uM"] == pytest.approx(total)
    assert s["unbound_uM_low"] == pytest.approx(total * 0.05) and s["unbound_uM_high"] == pytest.approx(total * 0.07)
    assert s["ratio_low"] == pytest.approx(total * 0.05 / par["ic50_uM"])
    assert s["ratio_high"] == pytest.approx(total * 0.07 / par["ic50_uM"])
    rit = REPORT["drugs"]["ritonavir"]["cyp3a4"]["scenarios"][0]
    assert rit["cmax_total_uM"] == pytest.approx(11.2 * 1000 / 720.9)       # ug/mL path (factor 1)
    assert rit["fu_low"] == 0.01 and rit["fu_high"] == 0.02


def test_comparison_with_reference_ratio_boundaries():
    assert pr.compare_to_reference(0.0199, 0.0199) == "below"
    assert pr.compare_to_reference(0.02, 0.02) == "at_or_above"
    assert pr.compare_to_reference(0.0201, 0.03) == "at_or_above"
    assert pr.compare_to_reference(0.015, 0.025) == "spans"
    assert pr.compare_to_reference(None, 0.5) == "unavailable"
    assert REPORT["drugs"]["ritonavir"]["cyp3a4"]["scenarios"][0]["comparison"] == "at_or_above"
    assert all(s["comparison"] == "below" for s in REPORT["drugs"]["itraconazole"]["cyp3a4"]["scenarios"])


def test_qualifications_stay_with_their_own_scenario_only():
    d = REPORT["drugs"]
    ita = d["itraconazole"]["cyp3a4"]["scenarios"]
    assert all("hydroxy-itraconazole" in s["caveat"] and "parent" in s["analyte"] for s in ita)
    assert "NOT at the 61.7 ng/mL Cmax" in d["paroxetine"]["cyp3a4"]["scenarios"][0]["caveat"]
    rit = d["ritonavir"]["cyp3a4"]["scenarios"][0]
    assert "not the current approved label" in rit["source_status"] and "2008" in rit["regimen"]
    assert "capsule" in rit["formulation"].lower() and "old capsule/solution label" in rit["caveat"]
    for name in ("fluconazole", "fluvoxamine"):
        for s in d[name]["cyp3a4"]["scenarios"]:
            assert "hydroxy" not in s["caveat"] and "2008" not in s["regimen"] and "draft" not in s["source_status"]


def test_itraconazole_keeps_four_isomer_aggregation_identity():
    ident = REPORT["drugs"]["itraconazole"]["identity"]
    assert ident["n_structures"] == 4 and ident["representation"] == "mixture_average_4_cis_isomers"
    assert ident["stereo_status"] == "mixture_of_four_cis_stereoisomers_equal_weight"


def test_report_json_is_strict_and_has_no_combined_or_reassuring_fields():
    blob = pr.dumps(REPORT)                         # allow_nan=False raises on NaN/inf
    json.loads(blob)
    low = pr.dumps(REPORT["drugs"]).lower()                  # per-drug content (the scope note itself says "no reassurance")
    for word in ('"risk', '"combined', "reassur", "inactive", "induction_class", '"safe"', "net_effect", '"ci_', "confidence"):
        assert word not in low
    assert REPORT["meta"]["fresh_run"] is False and "not from a new run" in REPORT["meta"]["note"]


def test_saved_set_evidence_is_recorded_and_not_labelled_as_panel_validation():
    ev = REPORT["meta"]["pxr_rule_evidence"]
    assert (ev["tp"], ev["fp"], ev["fn"], ev["tn"], ev["n"]) == (14, 4, 46, 133, 197)
    assert ev["tp"] + ev["fp"] + ev["fn"] + ev["tn"] == ev["n"]
    assert ev["tp"] + ev["fn"] == ev["measured_hits"] and ev["fp"] + ev["tn"] == ev["measured_non_hits"]
    assert "FDR belongs to the measured reference labels" in ev["measured_hit_definition"]
    assert any("do not validate the demo panel" in x for x in ev["limits"])


# ------------------------------------------------------------------------------ PXR rule edge cases
def test_pxr_rule_is_strictly_greater_than_one():
    assert pr.pxr_rule(1.0000001)["state"] == "hit"
    assert pr.pxr_rule(1.0)["state"] == "not_detected"
    assert pr.pxr_rule(0.999999)["state"] == "not_detected"
    assert pr.pxr_rule(-3.0)["label"] == pr.NO_HIT_LABEL


@pytest.mark.parametrize("bad", [None, float("nan"), float("inf"), float("-inf")])
def test_pxr_rule_missing_or_nonfinite_is_unavailable_never_a_negative(bad):
    r = pr.pxr_rule(bad)
    assert r["state"] == "unavailable" and r["label"] != pr.NO_HIT_LABEL


def test_parse_number_never_returns_zero_for_missing():
    for text in (None, "", " ", "NA", "nan", "inf", "-inf", "abc"):
        assert pr.parse_number(text) is None
    assert pr.parse_number("0") == 0.0 and pr.parse_number(" 1.5 ") == 1.5
    assert pr.uM_from_p(None) is None and pr.uM_from_p(float("nan")) is None and pr.uM_from_p(6.0) == 1.0


def test_missing_saved_values_stay_unavailable(tmp_path):
    def edit(rows):
        for r in rows:
            if r["drug"] == "verapamil":
                r["PXR_screen_log2fc_mean3"] = ""
                r["PXR_pEC50"] = "nan"
                r["CYP3A4_pIC50"] = ""
                r["CYP3A4_IC50_uM"] = ""
                r["PXR_EC50_uM"] = ""
            if r["drug"] == "rifampin":
                r["status"] = "FAILED: no response"
    rep = pr.load(PANEL, _variant(tmp_path, pred_edit=edit))
    v = rep["drugs"]["verapamil"]
    assert v["pxr"]["screen"]["rule"]["state"] == "unavailable" and v["pxr"]["screen"]["mean"] is None
    assert v["pxr"]["status"] == "unavailable" and v["pxr"]["ec50_uM"] is None
    assert v["cyp3a4"]["status"] == "unavailable" and v["cyp3a4"]["ic50_uM"] is None
    r = rep["drugs"]["rifampin"]                                   # a failed saved row never becomes zero or a negative
    assert r["pxr"]["ec50_uM"] is None and r["pxr"]["screen"]["rule"]["state"] == "unavailable"
    assert rep["meta"]["pxr_rule_hits_in_panel"] == 1              # only ritonavir remains
    pr.dumps(rep)


def test_exact_one_and_just_above_one_in_a_saved_variant(tmp_path):
    def edit(rows):
        for r in rows:
            if r["drug"] == "verapamil":
                r["PXR_screen_log2fc_mean3"] = "1.0"
            if r["drug"] == "rifampin":
                r["PXR_screen_log2fc_mean3"] = "1.0000001"
    rep = pr.load(PANEL, _variant(tmp_path, pred_edit=edit))
    assert rep["drugs"]["verapamil"]["pxr"]["screen"]["rule"]["state"] == "not_detected"
    assert rep["drugs"]["rifampin"]["pxr"]["screen"]["rule"]["state"] == "hit"


# ------------------------------------------------------------------------------ validation of inputs
def test_scenario_row_rejects_bad_units_fu_and_mismatched_stated_values():
    base = next(r for r in csv.DictReader(open(SC, newline="")) if r["drug"] == "paroxetine")
    ok = pr.scenario_row(base, 4.26)
    assert ok["ratio_low"] == pytest.approx(ok["unbound_uM_low"] / 4.26)
    for field, value in (("cmax_unit", "mg/L"), ("fu_low", "0"), ("fu_high", "1.5"), ("fu_low", "0.9"),
                         ("cmax_total", ""), ("mw_g_per_mol", "-1"), ("cmax_total_uM", "1.0"),
                         ("unbound_uM_low", "0.5"), ("evidence_status", "made_up")):
        bad = dict(base, **{field: value})
        with pytest.raises(pr.ReportInputError):
            pr.scenario_row(bad, 4.26)


def test_scenario_row_without_ic50_has_no_ratio_not_zero():
    base = next(r for r in csv.DictReader(open(SC, newline="")) if r["drug"] == "fluconazole")
    s = pr.scenario_row(base, None)
    assert s["ratio_low"] is None and s["ratio_high"] is None and s["comparison"] == "unavailable"


def test_ng_per_ml_is_scaled_by_0_001_and_ug_per_ml_by_1():
    assert pr.cmax_total_uM(88, "ng/mL", 318.33) == pytest.approx(0.27644, rel=1e-4)
    assert pr.cmax_total_uM(4.81, "ug/mL", 306.27) == pytest.approx(15.7051, rel=1e-5)
    assert pr.cmax_total_uM(None, "ng/mL", 300) is None
    with pytest.raises(pr.ReportInputError):
        pr.cmax_total_uM(1, "mg", 300)


def test_hash_pins_fail_closed(tmp_path):
    cfg = dict(config.PANEL_REPORT)
    cfg["predictions_sha256"] = "0" * 64
    with pytest.raises(pr.ReportInputError, match="pinned hash"):
        pr.load(PANEL, cfg)


def test_status_and_scenario_consistency_is_enforced(tmp_path):
    def status_edit(rows):
        for r in rows:
            if r["drug"] == "fluoxetine":
                r["status"] = "scenario_available"       # promises a scenario that has no rows
    cfg = _variant(tmp_path, status_edit=status_edit)
    with pytest.raises(pr.ReportInputError, match="promises a scenario"):
        pr.load(PANEL, cfg)


def test_unknown_drug_or_identity_mismatch_is_rejected(tmp_path):
    def scen_edit(rows):
        rows[0]["drug"] = "notadrug"
    with pytest.raises(pr.ReportInputError, match="not in the panel"):
        pr.load(PANEL, _variant(tmp_path, scen_edit=scen_edit))

    def pred_edit(rows):
        rows[0]["pubchem_cid"] = "1"
    with pytest.raises(pr.ReportInputError, match="differs from the GUI panel"):
        pr.load(PANEL, _variant(tmp_path, pred_edit=pred_edit))


def test_missing_column_is_rejected(tmp_path):
    cfg = _variant(tmp_path)
    text = Path(cfg["status"]).read_text().replace("reason", "why", 1)
    Path(cfg["status"]).write_text(text)
    cfg["status_sha256"] = pr._sha256(cfg["status"])
    with pytest.raises(pr.ReportInputError, match="lacks columns"):
        pr.load(PANEL, cfg)


# ------------------------------------------------------------------------------ server endpoint
def _serve(backend):
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), server_mod.make_handler(backend))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd


def test_panel_report_endpoint_serves_saved_report_and_fails_closed():
    class Dummy:
        def ready(self):
            return True

        def status(self):
            return {}
    good = _serve(server_mod.Backend(Dummy(), PANEL, panel_report=REPORT))
    try:
        body = json.load(urllib.request.urlopen(f"http://127.0.0.1:{good.server_port}/api/panel_report"))
        assert len(body["drugs"]) == 15 and body["meta"]["fresh_run"] is False
    finally:
        good.shutdown()
    bad = _serve(server_mod.Backend(Dummy(), PANEL, panel_report=None, panel_report_error="test failure"))
    try:
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(f"http://127.0.0.1:{bad.server_port}/api/panel_report")
        assert exc.value.code == 503
    finally:
        bad.shutdown()


# ------------------------------------------------------------------------------ interaction profile
def _row(regimen, comparison):
    return {"regimen": regimen, "comparison": comparison}


def test_every_drug_has_a_profile_of_at_most_two_sentences():
    for n, d in REPORT["drugs"].items():
        p = d["profile"]
        assert 1 <= len(p["sentences"]) <= 2 and p["text"] == " ".join(p["sentences"]), n
        assert p["text"].count(". ") + p["text"].endswith(".") <= 2, n
        assert len(p["text"]) < 190, (n, len(p["text"]))


def test_profile_wording_for_the_three_pxr_triggers_and_scenario_drugs():
    d = REPORT["drugs"]
    assert d["verapamil"]["profile"]["text"] == "Potential enzyme induction via PXR. CYP3A4 exposure assessment unavailable."
    assert d["rifampin"]["profile"]["text"] == "Potential enzyme induction via PXR. CYP3A4 exposure assessment unavailable."
    rit = d["ritonavir"]["profile"]["text"]
    assert rit.startswith("Potential enzyme induction via PXR and potential CYP3A4 inhibition at the evaluated 600 mg q12h regimen")
    assert "older 2008 label regimen" in rit and rit.endswith("Net effect not predicted.")
    flu = d["fluconazole"]["profile"]["text"]
    assert flu.startswith("Potential CYP3A4 inhibition at all 3 evaluated regimens (100, 200 and 400 mg qd).")
    assert flu.endswith("No PXR induction signal detected; activity not excluded.")
    assert "inhibition flag" in d["paroxetine"]["profile"]["text"] and "assumed unbound fraction" in d["paroxetine"]["profile"]["text"]
    assert "parent drug only" in d["itraconazole"]["profile"]["text"]
    assert "No CYP3A4 inhibition flag" in d["fluvoxamine"]["profile"]["text"] and "not excluded" in d["fluvoxamine"]["profile"]["text"]


def test_missing_exposure_is_unavailable_never_negative_and_non_trigger_is_never_inactive():
    for n, d in REPORT["drugs"].items():
        t = d["profile"]["text"]
        if not d["cyp3a4"]["scenarios"]:
            assert "CYP3A4 exposure assessment unavailable." in t and "No CYP3A4 inhibition flag" not in t, n
        if d["pxr"]["screen"]["rule"]["state"] == "not_detected":
            assert "activity not excluded" in t, n
        low = t.lower()
        for word in ("inactive", "safe", "established", "severe", "risk", "cancel", "no interaction", "hit"):
            assert word not in low, (n, word)


def test_profile_cases_and_qualifier_scope():
    flag, below = _row("600 mg q12h steady state, n=10", "at_or_above"), _row("100 mg qd, x", "below")
    assert interaction_text("hit", [flag]).startswith("Potential enzyme induction via PXR and potential CYP3A4 inhibition at the evaluated 600 mg q12h regimen.")
    assert interaction_text("not_detected", [flag]) == ("Potential CYP3A4 inhibition at the evaluated 600 mg q12h regimen. "
                                                         "No PXR induction signal detected; activity not excluded.")
    assert interaction_text("hit", [below]) == "Potential enzyme induction via PXR. No CYP3A4 inhibition flag at the evaluated 100 mg qd regimen; not excluded."
    assert interaction_text("hit", []) == "Potential enzyme induction via PXR. CYP3A4 exposure assessment unavailable."
    assert interaction_text("unavailable", []) == "PXR signal unavailable. CYP3A4 exposure assessment unavailable."
    mixed = interaction_text("not_detected", [_row("100 mg qd x7d", "below"), _row("400 mg qd x14d", "at_or_above")])
    assert mixed.startswith("Potential CYP3A4 inhibition at the evaluated 400 mg qd regimen but not 100 mg qd.")   # no silent highest-dose pick
    border = interaction_text("not_detected", [_row("30 mg qd", "spans")])
    assert border.endswith("CYP3A4 inhibition flag borderline at the evaluated 30 mg qd regimen.")
    assert interaction_text("hit", [_row("100 mg qd", "unavailable")]) == "Potential enzyme induction via PXR. CYP3A4 exposure assessment unavailable."
    assert "(older 2008 label regimen)" in interaction_text("hit", [flag], "older 2008 label regimen")
    assert "(" not in interaction_text("hit", [], "older 2008 label regimen")        # qualifier only when a scenario exists


def interaction_text(pxr_state, scenarios, qualifier=None):
    return pr.interaction_profile(pxr_state, scenarios, qualifier)["text"]


def test_dose_phrase_and_regimen_labels():
    assert pr.regimen_label("100 mg/day x10d, IR tablets, 30 healthy volunteers") == "100 mg/day"
    assert pr.regimen_label("200 mg bid, steady state") == "200 mg bid"
    assert pr.regimen_label("600 mg q12h steady state, n=10, patients") == "600 mg q12h"
    assert pr.dose_phrase(["100 mg qd", "200 mg qd", "200 mg bid"]) == "100 and 200 mg qd; 200 mg bid"
    assert pr.dose_phrase(["100 mg qd", "100 mg qd"]) == "100 mg qd"


def test_profile_qualifiers_must_be_supported_by_the_drugs_own_rows(tmp_path):
    def scen_edit(rows):
        for r in rows:
            if r["drug"] == "ritonavir":
                r["source_status"] = "current approved label"
    with pytest.raises(pr.ReportInputError, match="profile qualifier"):
        pr.load(PANEL, _variant(tmp_path, scen_edit=scen_edit))


# ------------------------------------------------------------------------------ presentation (static checks of gui/index.html)
INDEX = (REPO / "gui" / "index.html").read_text()


def test_cards_have_only_name_two_potencies_and_profile():
    for text in ('"PXR EC50"', '"CYP3A4 IC50"', "Predicted interaction profile", "rep.profile.text"):
        assert text in INDEX, text
    assert INDEX.index('"PXR EC50"') < INDEX.index('"CYP3A4 IC50"') < INDEX.index("Predicted interaction profile")


def test_removed_gui_elements_are_gone():
    for text in ("detailsDlg", "Exposure scenarios", "Exposure scenario unavailable", '"Details"', "openDetails", "regimenBlock",
                 "sha256", "liverNote", "smallbtn", "Basis and assumptions", "analysis/"):
        assert text not in INDEX, text
    assert INDEX.count("Research predictions, not a clinical risk rating.") == 1
    assert "discordance" not in INDEX.lower()
