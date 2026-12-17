"""Tests for the GUI panel scorers of the hERG head and the P-gp substrate head and their shared composer. No encoder, no checkpoints."""
from __future__ import annotations

import inspect
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import herg_panel as hp  # noqa: E402
import panel_compose as pc  # noqa: E402
import pgpsub_panel as sp  # noqa: E402


def mapping():
    return [{"drug": "a", "row_name": "a", "weight": "1"}, {"drug": "iso", "row_name": "iso#1", "weight": "0.5"},
            {"drug": "iso", "row_name": "iso#2", "weight": "0.5"}]


def probs():
    rng = np.random.default_rng(1)
    return rng.uniform(0.05, 0.95, size=(75, 3))


def test_compose_averages_isomers_per_member_then_members_and_flags_at_or_above_the_cutoff():
    p = probs()
    rows = {r["drug"]: r for r in pc.compose(["a", "iso#1", "iso#2"], p, p.mean(axis=0), mapping(), 0.5, "h")}
    assert float(rows["a"]["p_mean"]) == pytest.approx(p[:, 0].mean(), abs=1e-8)
    assert float(rows["iso"]["p_mean"]) == pytest.approx(((p[:, 1] + p[:, 2]) / 2).mean(), abs=1e-8)
    assert rows["iso"]["n_structures"] == 2
    assert all(r["flag"] == int(float(r["p_mean"]) >= 0.5) for r in rows.values())
    exact = float(rows["a"]["p_mean"])
    assert pc.compose(["a", "iso#1", "iso#2"], p, p.mean(axis=0), mapping(), exact - 1e-9, "h")[0]["flag"] == 1


def test_compose_stops_on_inconsistent_inputs():
    p = probs()
    names = ["a", "iso#1", "iso#2"]
    with pytest.raises(pc.ComposeStop):
        pc.compose(names, p[:74], p.mean(axis=0), mapping(), 0.5, "h")                      # not 75 members
    with pytest.raises(pc.ComposeStop):
        pc.compose(names, p, p.mean(axis=0) + 0.01, mapping(), 0.5, "h")                    # saved means differ
    with pytest.raises(pc.ComposeStop):
        pc.compose(names, p * 2, (p * 2).mean(axis=0), mapping(), 0.5, "h")                 # not probabilities
    with pytest.raises(pc.ComposeStop):
        pc.compose(names, p, p.mean(axis=0), mapping()[:2], 0.5, "h")                       # map does not cover the rows
    bad = [dict(m, weight="0.4") if m["drug"] == "iso" else m for m in mapping()]
    with pytest.raises(pc.ComposeStop):
        pc.compose(names, p, p.mean(axis=0), bad, 0.5, "h")                                 # weights do not sum to 1


def test_scorers_need_authorization_and_have_no_sealed_or_label_path():
    class A:
        authorize_inference = False

    for mod in (hp, sp):
        with pytest.raises(mod.PanelStop):
            mod.run_score(A())
    herg_src = inspect.getsource(hp)
    for forbidden in ("structures_holdout", "structures-holdout", "external_test", "external-test", "authorize_sealed"):
        assert forbidden not in herg_src
    sub_src = inspect.getsource(sp)
    assert "holdout-file" not in sub_src and "holdout_file" not in sub_src.replace("holdout_file_loaded", "")
    assert "--cutoff" not in inspect.getsource(hp.main) + inspect.getsource(sp.main)         # cutoffs come from the frozen files only
