"""Tests for the hERG liability note and the P-gp interaction note (display only; no model is run)."""
import copy
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402
from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import panel_ext as ext  # noqa: E402
from gui_backend import panel_heads as ph  # noqa: E402
from gui_backend import panel_pk as pk_mod  # noqa: E402
from gui_backend import panel_report as pr  # noqa: E402
from gui_backend import server as server_mod  # noqa: E402
from gui_backend import verdict as V  # noqa: E402

PANEL = panel_mod.load_panel()
REPORT, HEADS, PK = pr.load(PANEL), ph.load(PANEL), pk_mod.load(PANEL)
INDEX = (REPO / "gui" / "index.html").read_text()
THR = 0.4012973786666666


def scores(flagged, cutoff=0.5):
    return {n: {"state": "ok", "p_mean": 0.9 if n in flagged else 0.1, "p_member_sd": 0.01, "flag": n in flagged, "cutoff": cutoff}
            for n in PANEL}


def pgp(flagged):
    return {n: {"p_mean": 0.9 if n in flagged else 0.1, "p_member_sd": 0.01, "flag": n in flagged, "threshold": THR} for n in PANEL}


def build(pgp_set=None, herg=None, sub=None):
    return V.build_all(REPORT, HEADS, PK, None if pgp_set is None else pgp(pgp_set),
                       herg=None if herg is None else (herg if herg == V.UNAVAILABLE else scores(herg)),
                       pgpsub=None if sub is None else (sub if sub == V.UNAVAILABLE else scores(sub)))


def flags(built, a, b):
    return V.pair_verdict(built, a, b)["flags"]


# ----------------------------------------------------------------------------- the saved scores
def test_saved_scores_are_hash_pinned_cover_the_panel_and_follow_their_frozen_cutoffs():
    for load, cfg in ((ext.load_herg, config.PANEL_HERG), (ext.load_pgpsub, config.PANEL_PGPSUB)):
        saved = load(PANEL)
        assert set(saved) == set(PANEL) and len(saved) == 15
        assert all(v["flag"] == (v["p_mean"] >= v["cutoff"]) and v["state"] == "ok" for v in saved.values())
        with pytest.raises(pr.ReportInputError):
            load(PANEL, dict(cfg, predictions_sha256="0" * 64))
        with pytest.raises(pr.ReportInputError):
            load(PANEL, dict(cfg, frozen_sha256="0" * 64))
    assert ext.load_herg(PANEL)["verapamil"]["cutoff"] == 0.616494325213164
    assert ext.load_pgpsub(PANEL)["verapamil"]["cutoff"] == 0.6590085246666668


def test_a_failed_load_marks_only_the_notes_unavailable(monkeypatch):
    def boom(panel):
        raise pr.ReportInputError("hash differs")
    monkeypatch.setattr(ext, "load_herg", boom)
    herg, sub = server_mod.load_extension_scores(PANEL)
    assert herg == V.UNAVAILABLE and sub != V.UNAVAILABLE and set(sub) == set(PANEL)


# ----------------------------------------------------------------------------- hERG note
def test_herg_note_fires_on_a_predicted_exposure_increase_of_a_flagged_victim():
    built = build(herg={"ritonavir"})
    f = flags(built, "itraconazole", "ritonavir")
    assert f["itraconazole"]["direction"] == "raises"
    assert f["itraconazole"]["herg"]["state"] == "flagged"
    assert f["itraconazole"]["herg"]["text"] == (
        "Possible hERG liability: Itraconazole is predicted to raise ritonavir exposure, which could amplify ritonavir's predicted "
        "block of the hERG potassium channel. Blocking hERG can prolong the QT interval and increase the risk of dangerous heart rhythms.")
    assert f["ritonavir"]["direction"] == "raises" and f["ritonavir"]["herg"] is None     # itraconazole is not a flagged victim here


def test_herg_note_does_not_fire_without_a_predicted_increase_or_a_flagged_victim():
    assert flags(build(herg=set()), "itraconazole", "ritonavir")["itraconazole"]["herg"] is None          # victim not flagged
    lowers = flags(build(herg={"mirabegron"}), "mirabegron", "rifampin")["rifampin"]
    assert lowers["direction"] == "lowers" and lowers["herg"] is None                                    # induction lowers exposure
    none = flags(build(herg={"mirabegron"}), "fluoxetine", "mirabegron")["fluoxetine"]
    assert none["direction"] == "none" and none["herg"] is None
    assert flags(build(), "itraconazole", "ritonavir")["itraconazole"]["herg"] is None                    # not supplied at all


def test_herg_note_changes_no_estimate_badge_number_or_composite():
    plain = V.pair_verdict(build(), "itraconazole", "ritonavir")
    noted = V.pair_verdict(build(herg=set(PANEL)), "itraconazole", "ritonavir")
    for key in ("state", "text", "composite"):
        assert noted[key] == plain[key]
    for perp in ("itraconazole", "ritonavir"):
        a, b = dict(plain["flags"][perp]), dict(noted["flags"][perp])
        assert b.pop("herg") is not None and a.pop("herg") is None
        assert a == b


def test_an_unavailable_herg_result_is_stated_as_unavailable_never_as_negative():
    f = flags(build(herg=V.UNAVAILABLE), "itraconazole", "ritonavir")["itraconazole"]["herg"]
    assert f["state"] == "unavailable" and "unavailable" in f["text"] and "not a negative result" in f["text"]
    assert "block" not in f["text"] and "no hERG" not in f["text"]
    assert flags(build(herg=V.UNAVAILABLE), "mirabegron", "rifampin")["rifampin"]["herg"] is None     # no increase, nothing to qualify
    meta = build(herg=V.UNAVAILABLE)["meta"]["herg"]
    assert meta["state"] == "unavailable" and "does not mean the drug is safe" in meta["limitation"]


def test_herg_note_carries_no_number():
    for e in flags(build(herg=set(PANEL)), "itraconazole", "ritonavir").values():
        assert e["herg"] is None or not any(ch.isdigit() for ch in e["herg"]["text"])


# ----------------------------------------------------------------------------- P-gp interaction note
def test_pgp_interaction_note_needs_a_predicted_inhibitor_and_a_predicted_substrate():
    built = build(pgp_set={"fluvoxamine"}, sub={"pregabalin"})
    g = flags(built, "fluvoxamine", "pregabalin")["fluvoxamine"]["pgp"]
    assert g["kind"] == "interaction"
    assert g["text"] == g["line"] == ("Possible P-gp interaction: Fluvoxamine may inhibit intestinal P-gp, reducing efflux of Pregabalin "
                                      "back into the gut lumen and potentially increasing Pregabalin's oral bioavailability and systemic exposure.")
    assert flags(built, "fluvoxamine", "pregabalin")["pregabalin"]["pgp"] is None          # pregabalin is not a predicted inhibitor
    # substrate on the perpetrator's side alone, or inhibitor alone with a predicted non-substrate, gives no note
    assert flags(build(pgp_set=set(), sub={"pregabalin"}), "fluvoxamine", "pregabalin")["fluvoxamine"]["pgp"] is None
    assert flags(build(pgp_set={"fluvoxamine"}, sub=set()), "fluvoxamine", "pregabalin")["fluvoxamine"]["pgp"] is None


def test_pgp_note_works_in_both_directions_of_a_pair():
    built = build(pgp_set={"itraconazole", "ritonavir"}, sub={"itraconazole", "ritonavir"})
    f = flags(built, "itraconazole", "ritonavir")
    assert f["itraconazole"]["pgp"]["kind"] == f["ritonavir"]["pgp"]["kind"] == "interaction"
    only = build(pgp_set={"itraconazole", "ritonavir"}, sub={"ritonavir"})
    g = flags(only, "itraconazole", "ritonavir")
    assert g["itraconazole"]["pgp"]["kind"] == "interaction" and g["ritonavir"]["pgp"] is None


def test_an_unavailable_substrate_call_keeps_the_conditional_line_and_is_not_read_as_negative():
    for sub in (None, V.UNAVAILABLE):
        g = flags(build(pgp_set={"fluvoxamine"}, sub=sub), "fluvoxamine", "pregabalin")["fluvoxamine"]["pgp"]
        assert g["kind"] == "conditional"
        assert g["line"] == "Possibly raises Pregabalin's exposure if it is a P-gp substrate, by inhibiting P-glycoprotein."
    assert build(pgp_set={"fluvoxamine"}, sub=V.UNAVAILABLE)["meta"]["pgpsub"]["state"] == "unavailable"


def test_pgp_note_is_outside_the_direction_logic_and_carries_no_number():
    plain = V.pair_verdict(build(), "itraconazole", "ritonavir")
    noted = V.pair_verdict(build(pgp_set=set(PANEL), sub=set(PANEL)), "itraconazole", "ritonavir")
    for key in ("state", "text", "composite"):
        assert noted[key] == plain[key]
    for e in noted["flags"].values():
        assert not any(ch.isdigit() for ch in e["pgp"]["line"])
    quiet = V.pair_verdict(build(pgp_set={"levetiracetam"}, sub={"pregabalin"}), "levetiracetam", "pregabalin")
    assert quiet["state"] == "none" and quiet["directional"] == []
    assert quiet["flags"]["levetiracetam"]["pgp"]["kind"] == "interaction"     # still shown: independent of the CYP direction


# ----------------------------------------------------------------------------- the card
def test_card_renders_both_notes_under_the_flag_without_touching_the_badge():
    flag = INDEX[INDEX.index("function flagBlock"):INDEX.index("function headDetail")]
    assert "note(eff.herg" in flag and flag.index("eff.body") < flag.index("note(eff.herg") and "vbadge" in flag
    assert "note(eff.pgp" in flag and 'n.state === "unavailable"' in flag and "n.title" in flag and "n.body" in flag


def test_notes_carry_a_boxed_header_and_a_body_that_rejoin_to_the_text():
    built = build(pgp_set={"itraconazole"}, herg={"ritonavir"}, sub={"ritonavir"})
    f = flags(built, "itraconazole", "ritonavir")["itraconazole"]
    assert f["pgp"]["title"] == "Possible P-gp interaction" and f["herg"]["title"] == "Possible hERG liability"
    for n in (f["pgp"], f["herg"]):
        assert n["title"] + ": " + n["body"] == n["text"] and not n["body"].startswith(":")
