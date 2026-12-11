"""Standing label-vs-card comparison against the frozen FDA CYP3A classes (D047).

The cards are compared with FDA's own CYP3A inhibitor and inducer labels for the 15 panel drugs. The disagreements below are KNOWN and
recorded openly; this test pins the complete set, so the test fails if any drug's outcome changes in either direction (a fix or a
regression) until the record, the table below and Decisions.md are updated on purpose. It is a comparison, not validation of any score,
and FDA "not listed" is not a confirmed non-inhibitor or non-inducer.

Card call per drug (one-drug card, no pair): TDI route-out counts as a strong inhibition call (HIGH RISK); otherwise the inhibition tier
(HIGH / MODERATE / LOW) maps to strong / moderate / weak; no inhibition signal maps to none. Induction: a strong flag or none.
"""
import csv
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402
from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import panel_heads as ph  # noqa: E402
from gui_backend import panel_pk as pk_mod  # noqa: E402
from gui_backend import panel_report as pr  # noqa: E402
from gui_backend import verdict as V  # noqa: E402

PANEL = panel_mod.load_panel()
ALL = V.build_all(pr.load(PANEL), ph.load(PANEL), pk_mod.load(PANEL))
RANK = {"none": 0, "weak": 1, "moderate": 2, "strong": 3}


def _fda():
    pr._check_hash(config.FDA_CYP3A_CLASSES["path"], config.FDA_CYP3A_CLASSES["sha256"], "FDA CYP3A class table")
    pr._check_hash(config.FDA_CYP3A_CLASSES["source"], config.FDA_CYP3A_CLASSES["source_sha256"], "FDA CYP3A class source")
    with open(config.FDA_CYP3A_CLASSES["path"], newline="") as h:
        return {r["drug"]: r for r in csv.DictReader(h)}


def _card_inhibition(v):
    if v["verdict"] == "TDI":
        return "strong"                                              # HIGH RISK route-out
    if v["signals"]["inhibition"]:
        return {"HIGH": "strong", "MODERATE": "moderate", "LOW": "weak"}[v["inhibition_tier"]]
    return "none"


def _classify(fda_class, card):
    f = "none" if fda_class == "not_listed" else fda_class
    if f == card:
        return "match"
    if f == "none":
        return "flagged_but_fda_unlisted"
    if card == "none":
        return "miss"
    return "under_tier" if RANK[card] < RANK[f] else "over_tier"


# Recorded, known outcomes (2026-12-11). Four misses and two under-tiers are the named findings; the over-tier and the two
# flagged-but-unlisted drugs are the other disagreements in the same comparison and are recorded with them.
KNOWN_INHIBITION = {
    "clarithromycin": "miss", "erythromycin": "miss", "fluconazole": "miss", "fluvoxamine": "miss",
    "itraconazole": "under_tier", "ritonavir": "under_tier",
    "verapamil": "over_tier",
    "paroxetine": "flagged_but_fda_unlisted", "mirabegron": "flagged_but_fda_unlisted",
    "fluoxetine": "match", "levetiracetam": "match", "pregabalin": "match",
    "rifampin": "match", "carbamazepine": "match", "phenytoin": "match",
}


def test_frozen_table_covers_the_panel_and_records_the_fluvoxamine_conflict():
    fda = _fda()
    assert set(fda) == set(PANEL)
    assert fda["fluvoxamine"]["fda_cyp3a_inhibitor_class"] == "weak" and "CONFLICT" in fda["fluvoxamine"]["note"]
    assert "moderate inhibitor of CYP3A" in config.FDA_CYP3A_CLASSES["source"].read_text()      # the page B footnote is quoted
    with pytest.raises(pr.ReportInputError):
        pr._check_hash(config.FDA_CYP3A_CLASSES["path"], "0" * 64, "FDA CYP3A class table")      # fails closed on a changed table


def test_inhibition_label_vs_card_outcomes_are_pinned_openly():
    fda = _fda()
    got = {n: _classify(fda[n]["fda_cyp3a_inhibitor_class"], _card_inhibition(ALL["drugs"][n])) for n in PANEL}
    assert got == KNOWN_INHIBITION
    kinds = list(got.values())
    assert kinds.count("miss") == 4 and kinds.count("under_tier") == 2            # the named four misses and two under-tiers
    assert kinds.count("match") == 6 and len(kinds) == 15


def test_inducer_labels_match_but_only_circularly_for_the_three_defining_drugs():
    fda = _fda()
    strong = {n for n, r in fda.items() if r["fda_cyp3a_inducer_class"] == "strong"}
    flagged = {n for n, v in ALL["drugs"].items() if v["signals"]["induction"]}
    assert strong == set(config.FDA_STRONG_CYP3A_INDEX_INDUCERS) == flagged
    # circular by construction: the edge is the lowest score among exactly these three, so they cannot fall below it. The independent
    # part of the check is that none of the twelve unlisted drugs reaches the edge.
    assert all(ALL["drugs"][n]["details"]["induction_relative_to_reference"] < ALL["meta"]["induction_strong_edge"]
               for n in PANEL if n not in strong)


def test_comparison_is_a_reference_not_validation():
    text = (REPO / "gui_backend" / "tests" / "test_fda_label_comparison.py").read_text()
    assert "not validation" in text and "not a confirmed non-inhibitor" in text


def test_inhibition_limitation_is_stated_where_scope_is_stated():
    note = "fixed concentration with fm=1 and uncalibrated tiers"
    assert note in V.INHIBITION_LIMITATION and ALL["meta"]["inhibition_limitation"] == V.INHIBITION_LIMITATION
    assert "label-anchored freeze cycle is planned" in V.INHIBITION_LIMITATION
    assert note in (REPO / "README.md").read_text() and "D049" in (REPO / "gui_backend" / "verdict.py").read_text()
