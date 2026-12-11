"""Tests for the predicted interaction profile (no model is run; real saved files plus controlled variants)."""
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
SAVED = config.PANEL_REPORT["predictions"]


def _variant(tmp_path, pred_edit=None):
    """Copy the saved predictions, edit them, and return a cfg whose hash is re-pinned (hash check is tested apart)."""
    cfg = dict(config.PANEL_REPORT)
    rows = list(csv.DictReader(open(cfg["predictions"], newline="")))
    fields = list(rows[0].keys())
    if pred_edit:
        pred_edit(rows)
    dst = tmp_path / "predictions.csv"
    with open(dst, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    cfg["predictions"] = dst
    cfg["predictions_sha256"] = pr._sha256(dst)
    return cfg


EXPECTED = {
    "fluvoxamine": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6"]),
    "fluoxetine": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]),
    "paroxetine": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]),
    "mirabegron": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]),
    "clarithromycin": ("INHIBITOR", ["CYP2D6"]),
    "itraconazole": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]),
    "erythromycin": ("SILENT", []),
    "verapamil": ("MIXED", ["CYP1A2", "CYP2D6", "CYP3A4"]),
    "fluconazole": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]),
    "rifampin": ("MIXED", ["CYP2D6"]),
    "carbamazepine": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6"]),
    "phenytoin": ("INHIBITOR", ["CYP1A2", "CYP2C9", "CYP2D6"]),
    "ritonavir": ("MIXED", ["CYP2C9", "CYP2D6", "CYP3A4"]),
    "levetiracetam": ("SILENT", []),
    "pregabalin": ("SILENT", []),
}


# ------------------------------------------------------------------------------ the saved panel
def test_all_fifteen_drugs_present_in_panel_order():
    assert list(REPORT["drugs"]) == panel_mod.PANEL_ORDER and len(REPORT["drugs"]) == 15


def test_states_and_passing_isoforms_for_all_fifteen_drugs():
    assert set(EXPECTED) == set(panel_mod.PANEL_ORDER)
    for n, (state, passing) in EXPECTED.items():
        d = REPORT["drugs"][n]
        assert d["profile"]["state"] == state, n
        assert [e for e in pr.ENZYMES if d["cyp"][e]["passes"]] == passing, n
    assert REPORT["meta"]["state_counts"] == {"INHIBITOR": 9, "INDUCER": 0, "MIXED": 3, "SILENT": 3, "unavailable": 0}


def test_micromolar_conversions_and_ratios():
    for n, d in REPORT["drugs"].items():
        for e in pr.ENZYMES:
            c = d["cyp"][e]
            assert c["ic50_uM"] == pytest.approx(10 ** (6 - c["pIC50"]), rel=1e-12)
            assert c["ratio"] == pytest.approx(1 + 8.25 / c["ic50_uM"], rel=1e-12)
        assert d["pxr"]["ec50_uM"] == pytest.approx(10 ** (6 - d["pxr"]["pEC50"]), rel=1e-12)
    assert REPORT["drugs"]["rifampin"]["pxr"]["ec50_uM"] == pytest.approx(0.513, abs=0.001)
    assert REPORT["drugs"]["itraconazole"]["cyp"]["CYP3A4"]["ic50_uM"] == pytest.approx(1.70, abs=0.01)


def test_pxr_fold_is_two_to_the_log2fc_and_matches_saved_mean():
    rows = {r["drug"]: r for r in csv.DictReader(open(SAVED, newline=""))}
    for n, d in REPORT["drugs"].items():
        s = d["pxr"]["screen"]
        assert s["mean_log2fc"] == pytest.approx(float(rows[n]["PXR_screen_log2fc_mean3"]))
        assert s["fold"] == pytest.approx(2 ** s["mean_log2fc"])
        assert s["passes"] == (s["mean_log2fc"] >= 1.0)


def test_itraconazole_keeps_four_isomer_aggregation_identity():
    ident = REPORT["drugs"]["itraconazole"]["identity"]
    assert ident["n_structures"] == 4 and ident["representation"] == "mixture_average_4_cis_isomers"


def test_old_rule_and_scenario_machinery_are_gone():
    for name in ("cyp3a4_screen_max", "pxr_screen_min", "pxr_rule_threshold", "reference_ratio", "scenarios", "status"):
        assert name not in config.PANEL_REPORT, name
    for name in ("scenario_row", "pxr_rule", "compare_to_reference", "interaction_profile", "PXR_RULE_EVIDENCE"):
        assert not hasattr(pr, name), name


def test_report_json_is_strict_and_not_a_fresh_run():
    json.loads(pr.dumps(REPORT))                  # allow_nan=False raises on NaN/inf
    assert REPORT["meta"]["fresh_run"] is False and "not from a new run" in REPORT["meta"]["note"]


# ------------------------------------------------------------------------------ the rule
def test_inhibition_cutoff_boundaries():
    assert pr.inhibition_ratio(8.25 / 0.25) == pytest.approx(1.25)
    assert pr.inhibition_passes(1.25) is True and pr.inhibition_passes(1.2499999) is False
    assert pr.inhibition_passes(None) is None
    assert pr.inhibition_ratio(None) is None and pr.inhibition_ratio(0.0) is None and pr.inhibition_ratio(float("nan")) is None


def test_induction_cutoff_is_inclusive_at_one():
    assert pr.induction_passes(1.0) is True and pr.induction_passes(1.0000001) is True
    assert pr.induction_passes(0.9999999) is False and pr.induction_passes(-3.0) is False
    for bad in (None, float("nan"), float("inf"), float("-inf")):
        assert pr.induction_passes(bad) is None


def test_state_table():
    assert pr.classify(True, True) == "MIXED" and pr.classify(True, False) == "INHIBITOR"
    assert pr.classify(False, True) == "INDUCER" and pr.classify(False, False) == "SILENT"


def test_sentences_are_exact():
    at = "at the 8.25 \u00b5M screening concentration"
    four = ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"]
    assert pr.profile_sentence("INHIBITOR", four, "CYP2D6") == \
        f"Predicted to inhibit CYP1A2, CYP2C9, CYP2D6 and CYP3A4 {at}, most strongly CYP2D6. No PXR activation predicted, so no induction expected."
    assert pr.profile_sentence("INHIBITOR", ["CYP2D6"], "CYP2D6") == \
        f"Predicted to inhibit CYP2D6 {at}. No PXR activation predicted, so no induction expected."      # one isoform: no "most strongly"
    assert pr.profile_sentence("SILENT", []) == \
        f"No CYP inhibition or PXR activation predicted {at}, so no interaction is expected through these pathways."
    assert pr.profile_sentence("INDUCER", []) == \
        f"Predicted to activate PXR (induction potential) {at}. No CYP inhibition predicted, so no inhibition expected."
    assert pr.profile_sentence("MIXED", ["CYP2C9", "CYP2D6", "CYP3A4"], "CYP3A4") == \
        f"Opposing effects. Predicted to inhibit CYP2C9, CYP2D6 and CYP3A4 {at}, most strongly CYP3A4, and to activate PXR (induction potential)."
    assert pr.profile_sentence("MIXED", ["CYP2D6"], "CYP2D6") == \
        f"Opposing effects. Predicted to inhibit CYP2D6 {at}, and to activate PXR (induction potential)."


def test_strongest_isoform_is_the_lowest_ic50_among_those_passing():
    d = REPORT["drugs"]
    assert d["paroxetine"]["profile"]["strongest"] == "CYP2D6"
    assert d["paroxetine"]["profile"]["text"] == (
        "Predicted to inhibit CYP1A2, CYP2C9, CYP2D6 and CYP3A4 at the 8.25 \u00b5M screening concentration, most strongly CYP2D6. "
        "No PXR activation predicted, so no induction expected.")
    assert d["levetiracetam"]["profile"]["text"] == (
        "No CYP inhibition or PXR activation predicted at the 8.25 \u00b5M screening concentration, "
        "so no interaction is expected through these pathways.")
    assert d["ritonavir"]["profile"]["strongest"] == "CYP3A4"                         # IC50 1.95 uM is the lowest of the three passing
    assert d["clarithromycin"]["profile"]["strongest"] == "CYP2D6" and "most strongly" not in d["clarithromycin"]["profile"]["text"]
    for n, dr in d.items():
        passing = [e for e in pr.ENZYMES if dr["cyp"][e]["passes"]]
        if passing:
            assert dr["profile"]["strongest"] == min(passing, key=lambda e: dr["cyp"][e]["ic50_uM"]), n
        else:
            assert dr["profile"]["strongest"] is None, n


def test_profile_from_ratios_covers_all_four_states_and_missing():
    low = {e: 1.0 for e in pr.ENZYMES}
    hi = dict(low, CYP2C9=3.0)
    assert pr.profile(low, 0.0)["state"] == "SILENT"
    assert pr.profile(hi, 0.0)["state"] == "INHIBITOR"
    assert pr.profile(low, 1.0)["state"] == "INDUCER"
    assert pr.profile(hi, 1.5)["state"] == "MIXED"
    assert pr.profile(dict(hi, CYP1A2=None), 1.5)["state"] == "unavailable"
    assert pr.profile(hi, None)["state"] == "unavailable"


def test_every_drug_has_one_sentence_and_no_caveat_words():
    for n, d in REPORT["drugs"].items():
        t = d["profile"]["text"]
        assert " ".join(d["profile"]["sentences"]) == t and 1 <= len(d["profile"]["sentences"]) <= 2, n
        low = t.lower()
        for word in ("not excluded", "assum", "caveat", "unclear", "risk", "safe", "clinical"):
            assert word not in low, (n, word)


def test_detail_block_content():
    det = REPORT["drugs"]["ritonavir"]["detail"]
    assert "8.25" in det["scenario"] and det["state"] == "MIXED" and det["induction_fold_cutoff"] == 2.0
    blob = " ".join(det["notes"]).lower()
    for text in ("ki", "time-dependent", "vehicle baseline", "hepatocyte mrna", "reporter assay", "non-clinical"):
        assert text in blob, text


# ------------------------------------------------------------------------------ missing values and validation
def test_parse_number_never_returns_zero_for_missing():
    for text in (None, "", " ", "NA", "nan", "inf", "-inf", "abc"):
        assert pr.parse_number(text) is None
    assert pr.parse_number("0") == 0.0 and pr.parse_number(" 1.5 ") == 1.5
    assert pr.uM_from_p(None) is None and pr.uM_from_p(float("nan")) is None and pr.uM_from_p(6.0) == 1.0


def test_missing_saved_values_give_unavailable_never_a_state(tmp_path):
    def edit(rows):
        for r in rows:
            if r["drug"] == "verapamil":
                r["PXR_screen_log2fc_mean3"] = ""
            if r["drug"] == "fluoxetine":
                r["CYP2D6_pIC50"] = "nan"
            if r["drug"] == "rifampin":
                r["status"] = "FAILED: no response"
    rep = pr.load(PANEL, _variant(tmp_path, pred_edit=edit))
    for n in ("verapamil", "fluoxetine", "rifampin"):
        d = rep["drugs"][n]
        assert d["profile"]["state"] == "unavailable" and d["profile"]["text"] == pr.UNAVAILABLE_TEXT, n
    assert rep["drugs"]["rifampin"]["pxr"]["ec50_uM"] is None
    assert rep["drugs"]["fluoxetine"]["cyp"]["CYP2D6"]["passes"] is None
    assert rep["meta"]["state_counts"]["unavailable"] == 3
    pr.dumps(rep)


def test_exact_one_log2fc_is_induction_in_a_saved_variant(tmp_path):
    def edit(rows):
        for r in rows:
            if r["drug"] == "levetiracetam":
                r["PXR_screen_log2fc_mean3"] = "1.0"
    rep = pr.load(PANEL, _variant(tmp_path, pred_edit=edit))
    assert rep["drugs"]["levetiracetam"]["profile"]["state"] == "INDUCER"


def test_hash_pins_fail_closed():
    cfg = dict(config.PANEL_REPORT)
    cfg["predictions_sha256"] = "0" * 64
    with pytest.raises(pr.ReportInputError, match="pinned hash"):
        pr.load(PANEL, cfg)


def test_identity_mismatch_and_missing_column_are_rejected(tmp_path):
    def pred_edit(rows):
        rows[0]["pubchem_cid"] = "1"
    with pytest.raises(pr.ReportInputError, match="differs from the GUI panel"):
        pr.load(PANEL, _variant(tmp_path, pred_edit=pred_edit))
    cfg = _variant(tmp_path)
    Path(cfg["predictions"]).write_text(Path(cfg["predictions"]).read_text().replace("CYP2D6_pIC50", "x", 1))
    cfg["predictions_sha256"] = pr._sha256(cfg["predictions"])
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


# ------------------------------------------------------------------------------ presentation (static checks of gui/index.html)
INDEX = (REPO / "gui" / "index.html").read_text()


def test_cards_show_potencies_profile_and_collapsed_detail():
    for text in ('"PXR EC50"', '"CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"', "box.appendChild(flagBlock(",
                 "Concentration-dependent detail", 'el("details", "detail")'):
        assert text in INDEX, text
    assert INDEX.index("box.appendChild(flagBlock(") < INDEX.index("box.appendChild(headDetail(v, rep))")
    assert INDEX.index("function headDetail") < INDEX.index('"PXR EC50"') < INDEX.index("function drugPanel")   # potencies live inside the drop-down
    assert " open" not in INDEX[INDEX.index('el("details", "detail")'):][:60]        # collapsed by default


def test_removed_gui_elements_are_gone():
    for text in ("detailsDlg", "Exposure scenarios", "openDetails", "regimenBlock", "sha256", "liverNote", "smallbtn", "analysis/",
                 "openResults\"", "Open results", "Research predictions, not a clinical risk rating", "TRIPWIRE MEDICINE CABINET",
                 'id="bar"', "healthDetail", "liverShared", 'id="mode"'):
        assert text not in INDEX, text
    assert "discordance" not in INDEX.lower()


def test_title_card_cabinet_title_and_real_load_flow():
    for text in ("TRIPWIRE:", "A Drug-Drug-Interaction Liability Flagger", 'id="loadBtn"', "Load models", 'id="loadBar"',
                 "Medicine Cabinet: Select Drugs of Interest", "/api/load", "loadFraction", 'data-phase="title"'):
        assert text in INDEX, text
    assert INDEX.index("TRIPWIRE:") < INDEX.index("Medicine Cabinet: Select Drugs of Interest")
    assert 'fetch(API + "/api/load", { method: "POST" })' in INDEX            # the button really starts loading


def test_bottle_sprite_is_at_the_scene_pixel_scale():
    assert 'c.width = 24; c.height = 34' in INDEX and "const BOTTLE = [" not in INDEX


def test_wait_message_says_predictions_are_still_running():
    assert 'const HELD = "Predictions are still running..."' in INDEX
    assert "Finishing the illustrative animation" not in INDEX


def test_loading_message_is_only_the_several_minutes_note():
    assert 'loadMsg("(this may take several minutes)")' in INDEX
    assert 'loadMsg("Loading models: "' not in INDEX


def test_loading_bar_uses_whole_pixel_segments():
    for text in ("const BAR_SEGS = 24", "function layoutBar()", 'id="loadSegs"', "repeat(\" + BAR_SEGS + \", \" + w + \"px)"):
        assert text in INDEX, text
    assert "loadFill" not in INDEX and "repeating-linear-gradient(90deg, var(--amber)" not in INDEX
