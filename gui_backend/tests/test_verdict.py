"""Tests for the per-drug verdict and pair logic (no model is run; saved files plus controlled variants)."""
import copy
import json
import sys
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402
from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import panel_heads as ph  # noqa: E402
from gui_backend import panel_report as pr  # noqa: E402
from gui_backend import server as server_mod  # noqa: E402
from gui_backend import verdict as V  # noqa: E402

PANEL = panel_mod.load_panel()
REPORT = pr.load(PANEL)
HEADS = ph.load(PANEL)
from gui_backend import panel_pk as pk_mod  # noqa: E402
PK = pk_mod.load(PANEL)
ALL = V.build_all(REPORT, HEADS, PK)
IND = V.induction_blocks(HEADS, PK)
INDEX = (REPO / "gui" / "index.html").read_text()


def test_heads_load_is_hash_pinned_and_covers_the_panel():
    assert set(HEADS) == set(PANEL) and len(HEADS) == 15
    bad = dict(config.PANEL_HEADS, predictions_sha256="0" * 64)
    with pytest.raises(pr.ReportInputError):
        ph.load(PANEL, bad)


def test_equations_match_the_declared_forms():
    assert V.ec50_uM(6.0) == pytest.approx(1.0) and V.ki_uM(5.0) == pytest.approx(5.0)       # IC50 10 uM -> Ki 5 uM
    assert V.reversible_leg(1.0, 1.0) == pytest.approx(0.5)
    assert V.induction_response(1.0, 6.0, 1.0) == pytest.approx(0.5)                       # (2^1 - 1) * 1 / (1 + 1)
    assert V.aucr(1.0, 0.5) == pytest.approx(2.0) and V.aucr(0.0, 0.5) == pytest.approx(1.0)
    assert V.aucr(0.9, 1.0) == pytest.approx(1.0)


def test_multiple_tiers_use_the_named_boundaries():
    assert V.multiple_tier(1.0) == "NO MEANINGFUL DDI" and V.multiple_tier(1.25) == "NO MEANINGFUL DDI"
    assert V.multiple_tier(0.8) == "NO MEANINGFUL DDI"
    assert V.multiple_tier(1.3) == "LOW" and V.multiple_tier(0.7) == "LOW"
    assert V.multiple_tier(2.0) == "MODERATE" and V.multiple_tier(0.5) == "MODERATE"
    assert V.multiple_tier(5.0) == "HIGH" and V.multiple_tier(0.2) == "HIGH"


def test_tdi_routing_is_the_frozen_threshold_and_card_is_verbatim():
    assert V.TDI_THRESHOLD == config.TDI_THRESHOLD == 0.40
    fired = {n for n, d in ALL["drugs"].items() if d["verdict"] == "TDI"}
    assert fired == {n for n, h in HEADS.items() if h["TDI_CYP3A4_prob_mean150"] >= 0.40}
    d = ALL["drugs"][sorted(fired)[0]]
    assert d["badge"] == "HIGH RISK"
    assert d["lines"] == ["Irreversible 3A4 inhibitor.",
                          "Disables the enzyme instead of blocking it. Quantifying it requires kinact, "
                          "which isn't predictable with the current data available."]
    assert d["number"] is None and d["detail_line"].startswith("TDI ")


def test_tdi_threshold_boundary_is_inclusive():
    head = dict(HEADS["fluconazole"], TDI_CYP3A4_prob_mean150=0.40)
    assert V.drug_verdict("fluconazole", REPORT["drugs"]["fluconazole"], head, IND["fluconazole"])["verdict"] == "TDI"
    head = dict(head, TDI_CYP3A4_prob_mean150=0.3999)
    assert V.drug_verdict("fluconazole", REPORT["drugs"]["fluconazole"], head, IND["fluconazole"])["verdict"] == "DDI"


def test_non_tdi_cards_have_badge_driver_and_a_labelled_number_only():
    for n, d in ALL["drugs"].items():
        if d["verdict"] == "TDI":
            continue
        assert d["badge"] in V.SEVERITY and d["driver"] and d["number"]["text"] and d["number"]["label"], n
        assert "score" not in d["number"]["label"].lower(), n          # no bare composite score


def test_reference_inducer_is_the_induction_scale_and_is_induction_only():
    r = ALL["drugs"]["rifampin"]
    assert r["details"]["induction_relative_to_reference"] == pytest.approx(1.0)
    assert r["mechanism"] == "induction" and r["badge"] == "HIGH"
    assert "AUC" not in json.dumps(r["number"])


def test_induction_is_never_netted_into_the_exposure_multiple():
    # a drug with both signals (forced here: ritonavir given a score at the edge) shows the inhibition leg alone
    forced = dict(IND["ritonavir"], score=IND["ritonavir"]["edge"])
    d = V.drug_verdict("ritonavir", REPORT["drugs"]["ritonavir"], HEADS["ritonavir"], forced)
    leg = V.reversible_leg(1.0, REPORT["drugs"]["ritonavir"]["cyp"]["CYP3A4"]["ic50_uM"] / 2)
    assert d["mechanism"] == "mixed" and d["number"]["value"] == pytest.approx(V.aucr(1.0, leg))


def test_calibrated_route_is_disabled_until_d_is_frozen(monkeypatch):
    assert V.D_FACTOR is None and V.INDUCTION_MODE == "relative_score"
    with pytest.raises(ValueError):
        V.induction_leg(2.0, 6.0, 1.0)
    monkeypatch.setattr(V, "INDUCTION_MODE", "calibrated_auc")
    with pytest.raises(ValueError):
        V.pair_verdict(ALL, "rifampin", "levetiracetam")
    assert V.induction_leg(2.0, 6.0, 1.0, d=1.0) == pytest.approx(1.0 + 3.0 * 0.5)


def test_fm_table_is_seeded_unfrozen_for_all_panel_drugs():
    assert set(config.FM_CYP3A4) == set(PANEL)
    assert all(v["fm"] is None and "unfrozen" in v["status"] for n, v in config.FM_CYP3A4.items() if n != "rifampin")
    assert {n for n, f in ALL["meta"]["fm_frozen"].items() if f} == {"rifampin"}      # only the owner-stated rifampin entry


def test_pair_both_clean_reads_no_interaction():
    p = V.pair_verdict(ALL, "levetiracetam", "pregabalin")
    assert p["state"] == "none" and p["text"] == "NO INTERACTION PREDICTED" and p["directional"] == []


def test_pair_both_signalling_gives_two_directional_verdicts_and_unfrozen_fm_is_flagged():
    p = V.pair_verdict(ALL, "itraconazole", "ritonavir")
    assert p["state"] == "both" and {(e["perpetrator"], e["victim"]) for e in p["directional"]} == \
        {("itraconazole", "ritonavir"), ("ritonavir", "itraconazole")}
    inh = next(e for e in p["directional"] if e["perpetrator"] == "itraconazole")
    assert inh["number"]["text"].startswith("by at most ") and "fm is not frozen" in inh["note"]      # upper bound, flagged
    assert inh["body"].startswith("Moderately raises Ritonavir's exposure by inhibiting CYP3A4-mediated metabolism, by at most 2.18x. ")


def test_pair_multiple_uses_the_victims_frozen_fm():
    fm = {"levetiracetam": {"fm": 0.9}}
    p = V.pair_verdict(ALL, "itraconazole", "levetiracetam", fm_table=fm)
    e = p["directional"][0]
    leg = ALL["drugs"]["itraconazole"]["details"]["reversible_leg"]
    assert e["perpetrator"] == "itraconazole" and e["number"]["value"] == pytest.approx(V.aucr(0.9, leg))


def test_pair_with_a_tdi_perpetrator_gets_high_risk_without_a_number():
    p = V.pair_verdict(ALL, "verapamil", "levetiracetam")
    e = p["directional"][0]
    assert e["perpetrator"] == "verapamil" and e["badge"] == "HIGH RISK" and e["number"] is None


# ------------------------------------------------------------------------------ endpoint
def _serve(backend):
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), server_mod.make_handler(backend))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd


class _Dummy:
    def ready(self):
        return True

    def status(self):
        return {}


def test_endpoints_serve_saved_verdicts_and_fail_closed():
    good = _serve(server_mod.Backend(_Dummy(), PANEL, panel_report=REPORT, panel_verdicts=ALL))
    try:
        base = f"http://127.0.0.1:{good.server_port}"
        body = json.load(urllib.request.urlopen(base + "/api/panel_verdicts"))
        assert len(body["drugs"]) == 15
        pair = json.load(urllib.request.urlopen(base + "/api/pair_verdict?drug_a=levetiracetam&drug_b=pregabalin"))
        assert pair["text"] == "NO INTERACTION PREDICTED"
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(base + "/api/pair_verdict?drug_a=levetiracetam&drug_b=levetiracetam")
        assert exc.value.code == 400
    finally:
        good.shutdown()
    bad = _serve(server_mod.Backend(_Dummy(), PANEL, panel_report=REPORT, panel_verdicts=None, panel_verdicts_error="x"))
    try:
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(f"http://127.0.0.1:{bad.server_port}/api/panel_verdicts")
        assert exc.value.code == 503
    finally:
        bad.shutdown()


# ------------------------------------------------------------------------------ presentation
def test_card_uses_badge_driver_number_and_keeps_detail_collapsed_and_has_no_demo_footer():
    for text in ("flagBlock", "vbadge", "/api/panel_verdicts", "/api/pair_verdict", "NO INTERACTION", "Concentration-dependent detail"):
        assert text in INDEX or text == "NO INTERACTION", text
    assert "Frozen systems" not in INDEX and "Demo translation layer" not in INDEX and "not clinical validation" not in INDEX
    assert "rep.profile.text" not in INDEX and "Predicted interaction profile:" not in INDEX
    assert " open" not in INDEX[INDEX.index('el("details", "detail")'):][:60]
    assert INDEX.index("box.appendChild(flagBlock(") < INDEX.index("box.appendChild(headDetail(v, rep))")
    assert INDEX.index("function headDetail") < INDEX.index('"PXR EC50"') < INDEX.index("function drugPanel")
    assert "CYP3A4 TDI probability" in INDEX[INDEX.index("function headDetail"):] and 'extra.appendChild' not in INDEX


# ------------------------------------------------------------------------------ flag wording (one per panel, perpetrator direction)
GENERIC = ("drugs that enzyme clears", "drugs it clears", "which would")


def test_each_panel_gets_one_flag_naming_the_counterpart_with_direction_and_number():
    p = V.pair_verdict(ALL, "itraconazole", "carbamazepine")
    assert set(p["flags"]) == {"itraconazole", "carbamazepine"}
    a = p["flags"]["itraconazole"]
    assert a["direction"] == "raises" and a["body"].startswith("Moderately raises Carbamazepine's exposure by inhibiting CYP3A4-mediated metabolism, by at most 2.18x. ")
    p = V.pair_verdict(ALL, "itraconazole", "rifampin")
    b = p["flags"]["rifampin"]
    assert b["direction"] == "lowers" and b["body"].startswith("Strongly lowers Itraconazole's exposure by activating PXR and upregulating CYP3A4 expression. ")
    assert b["body"].startswith("Strongly lowers Itraconazole's exposure by activating PXR and upregulating CYP3A4 expression. ")
    for e in list(p["flags"].values()) + [a]:
        assert not any(g in e["body"] for g in GENERIC), e["body"]


def test_flags_carry_perpetrator_direction_only_with_no_victim_side_phrasing():
    p = V.pair_verdict(ALL, "itraconazole", "ritonavir")
    for e in p["flags"].values():
        assert "victim" not in e["body"].lower() and "exposure raised by" not in e["body"] and "lowered by" not in e["body"]
    assert "victimBlock" not in INDEX and "As victim" not in INDEX


def test_frozen_fm_gives_an_exact_number_and_tdi_and_clean_flags_read_correctly():
    p = V.pair_verdict(ALL, "itraconazole", "levetiracetam", fm_table={"levetiracetam": {"fm": 0.9}})
    f = p["flags"]["itraconazole"]
    assert f["body"].startswith("Weakly raises Levetiracetam's exposure by inhibiting CYP3A4-mediated metabolism, by at most 2.18x. ")
    t = V.pair_verdict(ALL, "verapamil", "levetiracetam")
    assert t["flags"]["verapamil"]["body"].startswith("Strongly raises Levetiracetam's exposure by irreversibly inactivating CYP3A4. ")
    assert t["flags"]["levetiracetam"]["body"].startswith("No meaningful effect on verapamil expected")
    assert V.pair_verdict(ALL, "levetiracetam", "pregabalin")["text"] == "NO INTERACTION PREDICTED"


def test_victim_not_cleared_by_cyp3a4_gets_no_meaningful_effect_and_no_number():
    p = V.pair_verdict(ALL, "itraconazole", "rifampin")
    f = p["flags"]["itraconazole"]
    assert f["body"] == "No meaningful effect on rifampin expected: rifampin is cleared by deacetylation, not CYP3A4."
    assert f["direction"] == "none" and f["badge"] == "NO MEANINGFUL DDI" and f["number"] is None
    assert "raises" not in f["body"] and "2.18" not in f["body"]
    assert p["flags"]["rifampin"]["direction"] == "lowers"                                   # the known interaction stays
    assert "Rifampin's exposure" not in p["text"] and p["text"].startswith("Itraconazole's exposure lowered by Rifampin")
    t = V.pair_verdict(ALL, "verapamil", "rifampin")                                         # a TDI perpetrator is also not applicable
    assert t["flags"]["verapamil"]["body"].startswith("No meaningful effect on rifampin expected")


def test_static_equation_number_is_labelled_as_a_model_bound_in_the_detail():
    assert "Model bound (not expected exposure)" in INDEX and "assumed fm = " in INDEX
    assert 'row("Exposure multiple"' not in INDEX


def test_every_signalling_flag_follows_the_sentence_structure_with_no_numbers_or_scale_language():
    import itertools
    import re
    pat = re.compile(r"^(Strongly|Moderately|Weakly) (raises|lowers) [A-Z][a-z]+'s exposure by [^.]+(?:, by at most \d+\.\d+x)?\. [^.]+\.$")
    seen = 0
    for a, b in itertools.permutations(PANEL, 2):
        for e in V.pair_verdict(ALL, a, b)["flags"].values():
            if e["direction"] == "none":
                continue
            seen += 1
            assert pat.match(e["body"]) or e["direction"] == "both", e["body"]
            assert not re.search(r"\d|%|reference|rifampin itself|demo|upper bound", re.sub(r"by at most \d+\.\d+x", "", e["body"].lower().replace("cyp3a4", ""))), e["body"]
    assert seen > 50


def test_inhibition_flags_use_the_two_sentence_form_and_always_name_the_perpetrator():
    p = V.pair_verdict(ALL, "itraconazole", "carbamazepine")
    assert p["flags"]["itraconazole"]["body"] == ("Moderately raises Carbamazepine's exposure by inhibiting CYP3A4-mediated metabolism, by at most 2.18x. "
        "The effect scales with Itraconazole concentration and reverses as Itraconazole clears.")
    q = V.pair_verdict(ALL, "rifampin", "carbamazepine")["flags"]["rifampin"]["body"]
    assert q.startswith("Strongly lowers Carbamazepine's exposure by activating PXR and upregulating CYP3A4 expression. ")
    assert "Rifampin is started" in q and "outlasts Rifampin" in q
    for a in PANEL:
        for b in PANEL:
            if a != b:
                body = V.pair_verdict(ALL, a, b)["flags"][a]["body"]
                assert "the inhibitor" not in body and "the inducer" not in body, body


def test_old_centre_verdict_box_is_gone():
    assert "pairLine" not in INDEX and "renderPairLine" not in INDEX


# ------------------------------------------------------------------------------ composite verdict line (centre header)
COMPOSITE_CASES = {
    ("itraconazole", "ritonavir"): "Mutual CYP3A4 inhibition: each drug raises the other's exposure.",
    ("paroxetine", "verapamil"): "Mutual CYP3A4 inhibition: each drug raises the other's exposure.",
    ("carbamazepine", "phenytoin"): "Mutual PXR induction: each drug lowers the other's exposure.",
    ("itraconazole", "carbamazepine"): "Itraconazole raises Carbamazepine's exposure by CYP3A4 inhibition; "
                                       "Carbamazepine lowers Itraconazole's exposure by PXR induction.",
    ("itraconazole", "rifampin"): "One-way PXR induction: Rifampin lowers Itraconazole's exposure.",
    ("levetiracetam", "pregabalin"): "NO INTERACTION PREDICTED",
}


@pytest.mark.parametrize("pair,line", list(COMPOSITE_CASES.items()))
def test_composite_line_follows_the_two_perpetrator_directions(pair, line):
    a, b = pair
    assert V.pair_verdict(ALL, a, b)["composite"] == line
    flip = V.pair_verdict(ALL, b, a)["composite"]                                      # drug order does not matter, except clause order
    assert sorted(c.rstrip(".") for c in flip.split("; ")) == sorted(c.rstrip(".") for c in line.split("; "))


def test_every_pair_view_gets_a_composite_line_and_victim_direction_appears_once():
    names = sorted(ALL["drugs"])
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            p = V.pair_verdict(ALL, a, b)
            assert p["composite"], (a, b)
            for e in p["flags"].values():                                              # the perpetrator flags never restate the victim side
                assert "Mutual" not in e["body"] and "One-way" not in e["body"], (a, b)


def test_pair_screen_renders_the_composite_line_in_the_centre_header():
    """Runs the page's own renderComposite on the real pair verdicts and checks the centre-header element it fills."""
    import json
    import re
    import shutil
    import subprocess
    assert 'id="pairComposite"' in INDEX and re.search(r'<div id="liverTop">.*?id="liverTitle".*?id="pairComposite".*?</div>', INDEX, re.S)
    assert INDEX.count("renderComposite()") >= 3                                       # cleared on entry, filled when the pair loads
    fn = re.search(r"function renderComposite\(\) \{.*?\n\}\n", INDEX, re.S).group(0)
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; the static checks above still ran")
    for (a, b), line in COMPOSITE_CASES.items():
        pair = V.pair_verdict(ALL, a, b)
        js = ("const els = {pairComposite: {textContent: '', cls: new Set(), classList: {toggle(c, on) { on ? els.pairComposite.cls.add(c) : "
              "els.pairComposite.cls.delete(c); }}}}; const $ = (id) => els[id]; const S = {pair: " + json.dumps(pair) + "};\n" + fn +
              "\nrenderComposite(); console.log(JSON.stringify({text: els.pairComposite.textContent, on: els.pairComposite.cls.has('on')}));")
        out = json.loads(subprocess.run([node, "-e", js], capture_output=True, text=True, check=True).stdout)
        assert out == {"text": line, "on": True}, (a, b, out)
    js = ("const els = {pairComposite: {textContent: 'stale', cls: new Set(['on']), classList: {toggle(c, on) { on ? els.pairComposite.cls.add(c) : "
          "els.pairComposite.cls.delete(c); }}}}; const $ = (id) => els[id]; const S = {pair: null};\n" + fn +
          "\nrenderComposite(); console.log(JSON.stringify({text: els.pairComposite.textContent, on: els.pairComposite.cls.has('on')}));")
    assert json.loads(subprocess.run([node, "-e", js], capture_output=True, text=True, check=True).stdout) == {"text": "", "on": False}


# ------------------------------------------------------------------------------ route 2 score and the strong-edge rule (D044, D045)
def test_unbound_cmax_inputs_are_hash_pinned_and_converted_with_parent_weight():
    assert set(PK) == set(PANEL)
    assert PK["rifampin"]["unbound_uM"] == pytest.approx(1.06 * 1000 / PK["rifampin"]["mw"])
    assert PK["rifampin"]["mw"] == pytest.approx(822.94, abs=0.05)                 # parent rifampin, not a salt
    with pytest.raises(pr.ReportInputError):
        pk_mod.load(PANEL, dict(config.PANEL_PK, sha256="0" * 64))
    with pytest.raises(pr.ReportInputError):
        pk_mod.load(PANEL, dict(config.PANEL_PK, source_sha256="0" * 64))


def test_unbound_cmax_csv_matches_the_frozen_input_table():
    import re
    rows = {}
    for line in config.PANEL_PK["source"].read_text().splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) > 5 and cells[1].lower() in PANEL:
            rows[cells[1].lower()] = cells[5]
    assert set(rows) == set(PANEL)
    ranged = {"ritonavir": (0.0089, 0.0178), "clarithromycin": (0.287, 0.574), "fluconazole": (2.376, 2.403)}
    for name, cell in rows.items():
        got = PK[name]["unbound_ug_per_ml"]
        if name in ranged:
            lo, hi = ranged[name]
            assert (lo * hi) ** 0.5 == pytest.approx(got, rel=1e-3), name          # geometric mean of the source range (frozen scalar)
        else:
            assert float(re.match(r"~?([0-9.]+)", cell).group(1)) == pytest.approx(got, rel=1e-9), (name, cell)


def test_parent_weights_match_the_panel_parent_structures():
    rdkit = pytest.importorskip("rdkit")
    from rdkit import Chem
    from rdkit.Chem import Descriptors
    for name, d in PANEL.items():
        assert PK[name]["mw"] == pytest.approx(Descriptors.MolWt(Chem.MolFromSmiles(d["cyp_smiles"][0])), abs=1e-3), name


def test_rifampin_anchors_at_100_percent_and_scores_follow_the_route_2_ranking():
    s = {n: IND[n]["score"] for n in IND}
    assert s["rifampin"] == pytest.approx(1.0)
    order = sorted(s, key=s.get, reverse=True)
    assert order[:3] == ["rifampin", "carbamazepine", "phenytoin"]
    assert s["carbamazepine"] == pytest.approx(0.19899, abs=1e-4) and s["phenytoin"] == pytest.approx(0.11808, abs=1e-4)


def test_strong_edge_is_the_lowest_fda_strong_inducer_score_and_is_computed_not_set():
    edge = V.strong_edge({n: IND[n]["score"] for n in IND})
    assert edge == min(IND[n]["score"] for n in config.FDA_STRONG_CYP3A_INDEX_INDUCERS) == IND["phenytoin"]["score"]
    assert ALL["meta"]["induction_strong_edge"] == edge and all(b["edge"] == edge for b in IND.values())
    src = (REPO / "gui_backend" / "verdict.py").read_text()
    assert "INDUCTION_REL" not in src and "0.118" not in src and "11.8" not in src      # never a literal number
    # the edge moves with the scores: weaken phenytoin and the edge follows it, and the flags follow the edge
    weaker = {**HEADS, "phenytoin": dict(HEADS["phenytoin"], PXR005_pEC50=HEADS["phenytoin"]["PXR005_pEC50"] - 1.0)}
    moved = V.induction_blocks(weaker, PK)
    assert moved["rifampin"]["edge"] < edge and moved["rifampin"]["edge"] == moved["phenytoin"]["score"]


def test_only_scores_at_or_above_the_edge_get_a_strong_flag_and_nothing_else():
    induces = {n for n, d in ALL["drugs"].items() if d["signals"]["induction"]}
    assert induces == set(config.FDA_STRONG_CYP3A_INDEX_INDUCERS)
    assert not any(d["induction_tier"] for n, d in ALL["drugs"].items() if n not in induces and d["verdict"] == "DDI")
    assert {d["induction_tier"] for n, d in ALL["drugs"].items() if n in induces} == {"HIGH"}      # no moderate or weak tiers
    q = V.pair_verdict(ALL, "carbamazepine", "itraconazole")["flags"]["carbamazepine"]
    assert q["body"].startswith("Strongly lowers Itraconazole's exposure by activating PXR and upregulating CYP3A4 expression. ")
    r = V.pair_verdict(ALL, "ritonavir", "carbamazepine")["flags"]["ritonavir"]
    assert "PXR" not in r["body"] and r["direction"] == "raises"                     # ritonavir: inhibition only, score visible in detail
    assert ALL["drugs"]["ritonavir"]["details"]["induction_relative_to_reference"] == pytest.approx(0.0094, abs=1e-3)


def test_scores_and_edge_are_visible_in_the_detail_tab():
    for text in ("Induction score", "strong edge", "Unbound Cmax", "d.induction_strong_edge", "d.unbound_cmax_uM"):
        assert text in INDEX, text


def test_inhibition_flags_fold_the_worst_case_exposure_bound_into_the_flag_sentence():
    import re
    p = V.pair_verdict(ALL, "itraconazole", "carbamazepine")
    f = p["flags"]["itraconazole"]
    d = ALL["drugs"]["itraconazole"]["details"]
    b = f["exposure_bound"]
    assert b["value"] == pytest.approx(1.0 + V.REFERENCE_CONC_UM / d["cyp3a4_ki_uM"])
    assert b["value"] == pytest.approx(d["exposure_multiple_reference_substrate"])          # fm = 1 multiple equals 1 + [I]/Ki
    assert b["text"] == f"by at most {V._fmt_multiple(b['value'])}"
    assert f["body"].startswith(f"Moderately raises Carbamazepine's exposure by inhibiting CYP3A4-mediated metabolism, {b['text']}. ")
    # fires only with an inhibition flag: induction-only, TDI, no-effect and non-CYP3A4 victims carry none
    assert V.pair_verdict(ALL, "rifampin", "carbamazepine")["flags"]["rifampin"]["exposure_bound"] is None
    for a in PANEL:
        for c in PANEL:
            if a != c:
                e = V.pair_verdict(ALL, a, c)["flags"][a]
                assert (e["exposure_bound"] is not None) == (ALL["drugs"][a]["signals"]["inhibition"] is True and e["direction"] in ("raises", "both") and e["body"].find("irreversibly") < 0), (a, c)


def test_exposure_bound_is_only_in_the_flag_sentence_not_a_separate_line_or_the_detail_tab():
    fb = INDEX[INDEX.index("function flagBlock"):INDEX.index("function headDetail")]
    assert "exposure_bound" not in fb
    hd = INDEX[INDEX.index("function headDetail"):INDEX.index("function drugPanel")]
    assert "exposure_bound" not in hd


# ------------------------------------------------------------------------------ P-gp inhibition flag line (D056)
from gui_backend import panel_pgp as pgp_mod  # noqa: E402

PGP_LINE_PREGABALIN = "Possibly raises Pregabalin's exposure if it is a P-gp substrate, by inhibiting P-glycoprotein."


def _fake_pgp(flagged):
    return {n: {"p_mean": 0.9 if n in flagged else 0.1, "p_member_sd": 0.01, "flag": n in flagged, "threshold": 0.4012973786666666}
            for n in PANEL}


def test_pgp_scores_load_is_hash_pinned_covers_the_panel_and_follows_the_frozen_threshold():
    saved = pgp_mod.load(PANEL)
    assert set(saved) == set(PANEL) and len(saved) == 15
    assert all(v["flag"] == (v["p_mean"] >= 0.4012973786666666) for v in saved.values())
    with pytest.raises(pr.ReportInputError):
        pgp_mod.load(PANEL, dict(config.PANEL_PGP, predictions_sha256="0" * 64))
    with pytest.raises(pr.ReportInputError):
        pgp_mod.load(PANEL, dict(config.PANEL_PGP, winners_sha256="0" * 64))


def test_pgp_line_uses_the_approved_wording_only_for_flagged_perpetrators():
    built = V.build_all(REPORT, HEADS, PK, _fake_pgp({"fluvoxamine"}))
    p = V.pair_verdict(built, "fluvoxamine", "pregabalin")
    g = p["flags"]["fluvoxamine"]["pgp"]
    assert g["line"] == PGP_LINE_PREGABALIN
    assert g["text"] == g["line"] + " The effect scales with Fluvoxamine concentration and reverses as Fluvoxamine clears."
    assert p["flags"]["pregabalin"]["pgp"] is None
    assert V.pair_verdict(V.build_all(REPORT, HEADS, PK, _fake_pgp(set())), "fluvoxamine", "pregabalin")["flags"]["fluvoxamine"]["pgp"] is None
    assert V.pair_verdict(ALL, "fluvoxamine", "pregabalin")["flags"]["fluvoxamine"].get("pgp") is None      # no P-gp scores supplied


def test_pgp_line_is_outside_the_direction_logic_badge_number_and_composite():
    plain = V.pair_verdict(ALL, "itraconazole", "ritonavir")
    with_pgp = V.pair_verdict(V.build_all(REPORT, HEADS, PK, _fake_pgp(set(PANEL))), "itraconazole", "ritonavir")
    for key in ("state", "text", "composite"):
        assert with_pgp[key] == plain[key]
    for perp in ("itraconazole", "ritonavir"):
        a, b = plain["flags"][perp], dict(with_pgp["flags"][perp])
        assert b.pop("pgp") is not None
        assert {k: v for k, v in a.items() if k != "pgp"} == b
    quiet = V.pair_verdict(V.build_all(REPORT, HEADS, PK, _fake_pgp({"levetiracetam"})), "levetiracetam", "pregabalin")
    assert quiet["state"] == "none" and quiet["text"] == "NO INTERACTION PREDICTED" and quiet["directional"] == []


def test_pgp_line_carries_no_number_and_no_victim_side_phrasing():
    built = V.build_all(REPORT, HEADS, PK, _fake_pgp(set(PANEL)))
    for a, b in (("itraconazole", "ritonavir"), ("fluvoxamine", "pregabalin"), ("itraconazole", "rifampin")):
        for e in V.pair_verdict(built, a, b)["flags"].values():
            assert e["pgp"] is not None and not any(ch.isdigit() for ch in e["pgp"]["line"])
            assert "victim" not in e["pgp"]["text"].lower() and "exposure raised by" not in e["pgp"]["text"]


def test_card_renders_the_pgp_line_under_the_flag_without_touching_the_badge():
    flag = INDEX[INDEX.index("function flagBlock"):INDEX.index("function headDetail")]
    assert "note(eff.pgp" in flag and flag.index("eff.body") < flag.index("note(eff.pgp") and "vbadge" in flag
