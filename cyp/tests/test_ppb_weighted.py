"""Tests for the D060 weighted-C comparison (ppb_weighted pure parts).

No checkpoints, no chemprop, no real encoder; the encoder path is the unchanged `sub_run` machinery, exercised by the
one-member timing run.
"""
from __future__ import annotations

import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import ppb_data as pd  # noqa: E402
import ppb_head as ph  # noqa: E402
import ppb_weighted as pw  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d059_ppb/ppb_config_v1.json"
EDGES = [90.0, 99.0, 99.9]


def pbs():
    # band counts 4 / 2 / 3 / 1 (N = 10): <90, 90-<99, 99-<99.9, >=99.9
    return [10.0, 50.0, 80.0, 89.9, 90.0, 98.9, 99.0, 99.5, 99.89, 99.95]


def test_weights_follow_the_formula_with_hand_counted_bands():
    w, info = pw.band_weights(pbs(), EDGES)
    assert info["band_counts"] == {"<90": 4, "90-<99": 2, "99-<99.9": 3, ">=99.9": 1}
    assert w.tolist() == pytest.approx([10 / 16] * 4 + [10 / 8] * 2 + [10 / 12] * 3 + [10 / 4])
    assert w.sum() == pytest.approx(10.0) and info["weight_sum"] == pytest.approx(10.0) and (w > 0).all()
    assert info["effective_sample_size"] == pytest.approx(w.sum() ** 2 / (w ** 2).sum()) and info["effective_sample_size"] < 10
    assert info["band_weights"][">=99.9"] == pytest.approx(2.5)


def test_band_edges_belong_to_the_upper_band_and_a_band_index_matches_the_labels():
    assert [pw.band_index(v, EDGES) for v in (89.99, 90.0, 98.99, 99.0, 99.89, 99.9, 99.95)] == [0, 1, 1, 2, 2, 3, 3]


def test_an_empty_band_in_a_training_fold_stops_the_run():
    with pytest.raises(pw.WStop):
        pw.band_weights([10.0, 50.0, 95.0, 99.5], EDGES)           # no >=99.9 row
    with pytest.raises(pw.WStop):
        pw.band_weights([], EDGES)
    with pytest.raises(pw.WStop):
        pw.band_weights(pbs(), [90.0, 99.0])                        # only three bands


def test_weights_use_the_training_rows_only_and_the_config_bands():
    cfg = json.loads(CONFIG.read_text())
    assert cfg["reporting"]["bins_percent_bound"] == EDGES
    assert list(inspect.signature(pw.band_weights).parameters) == ["pb_values", "edges"]


def lgbm_params():
    return dict(json.loads(CONFIG.read_text())["arms"]["C"]["params"], n_estimators=40)


def test_weighted_lgbm_with_unit_weights_matches_the_race_fit_and_real_weights_change_it():
    pytest.importorskip("lightgbm")
    rng = np.random.default_rng(2)
    x = rng.normal(size=(240, 6))
    y = 0.6 * x[:, 0] + rng.normal(scale=0.2, size=240)
    base = ph.fit_lgbm_regressor(lgbm_params(), x[:200], y[:200], 7, 1)["predict"](x[200:])
    ones = pw.fit_weighted_lgbm(lgbm_params(), x[:200], y[:200], np.ones(200), 7, 1)["predict"](x[200:])
    assert np.allclose(base, ones, atol=1e-9)
    w = np.where(y[:200] > 1.0, 12.0, 0.5)
    heavy = pw.fit_weighted_lgbm(lgbm_params(), x[:200], y[:200], w, 7, 1)["predict"](x[200:])
    assert not np.allclose(base, heavy)
    assert np.allclose(heavy, pw.fit_weighted_lgbm(lgbm_params(), x[:200], y[:200], w, 7, 1)["predict"](x[200:]))


def test_weighted_fit_refuses_bad_weights_objective_or_threads():
    pytest.importorskip("lightgbm")
    x, y = np.zeros((20, 3)) + np.arange(20)[:, None], np.arange(20, dtype=float)
    for w in (np.zeros(20), np.full(20, np.nan), np.ones(19)):
        with pytest.raises(pw.WStop):
            pw.fit_weighted_lgbm(lgbm_params(), x, y, w, 1, 1)
    with pytest.raises(pw.WStop):
        pw.fit_weighted_lgbm(dict(lgbm_params(), objective="binary"), x, y, np.ones(20), 1, 1)
    with pytest.raises(pw.WStop):
        pw.fit_weighted_lgbm(lgbm_params(), x, y, np.ones(20), 1, None)


def test_band_maes_report_each_band_and_none_for_an_empty_one():
    pb = [50.0, 95.0, 99.5]
    y = [-0.3, -1.3, -2.3]
    out = pw.band_maes(pb, y, [-0.1, -1.3, -2.0], EDGES)
    assert out[0] == {"n": 1, "mae": pytest.approx(0.2)} and out[1]["mae"] == pytest.approx(0.0)
    assert out[2]["mae"] == pytest.approx(0.3) and out[3] == {"n": 0, "mae": None}


def test_refit_check_passes_within_tolerance_and_stops_beyond_it_or_on_a_different_set():
    saved = {"a": -1.0, "b": -2.0}
    assert pw.check_refit(saved, {"a": -1.0, "b": -2.0 + 5e-6}, 1e-5) == pytest.approx(5e-6)
    with pytest.raises(pw.WStop):
        pw.check_refit(saved, {"a": -1.0, "b": -2.1}, 1e-5)
    with pytest.raises(pw.WStop):
        pw.check_refit(saved, {"a": -1.0}, 1e-5)


def member(cell, mae_w, mae_u, bands):
    return {"cell_index": cell, "mae_w": mae_w, "mae_u": mae_u,
            "bands": {b: {"n": n, "mae_w": mw, "mae_u": mu} for b, (n, mw, mu) in enumerate(bands)}}


def bands(diffs, n=3):
    return [(n if d is not None else 0, 0.5 + (d or 0.0), 0.5) for d in diffs]


def test_paired_summary_signs_counts_and_skips_members_without_a_band():
    members = [member(0, 0.38, 0.40, bands([-0.02, 0.01, -0.1, -0.3])),
               member(1, 0.41, 0.40, bands([0.0, 0.03, -0.2, None])),
               member(2, 0.39, 0.40, bands([-0.05, -0.01, 0.1, -0.5]))]
    s = pw.paired_summary(members)
    assert s["overall"]["mean"] == pytest.approx(np.mean([-0.02, 0.01, -0.01])) and s["overall"]["members_better"] == 2
    assert s["bands"][3]["n_defined"] == 2 and s["bands"][3]["mean"] == pytest.approx(-0.4)
    assert s["bands"][2]["mean"] == pytest.approx(np.mean([-0.1, -0.2, 0.1]))
    with pytest.raises(pw.WStop):
        pw.paired_summary([])


def paired(overall, b1, b2, b3):
    mk = lambda m: {"mean": m, "sd": 0.1, "n_defined": 75, "n_undefined": 0, "members_better": 40}  # noqa: E731
    return {"overall": mk(overall), "bands": {0: mk(0.0), 1: mk(b1), 2: mk(b2), 3: mk(b3)}}


def test_preference_needs_all_three_clauses_and_equality_passes_only_the_bulk_clause():
    assert pw.preference(paired(-0.01, 0.0, -0.1, -0.3))["weighted_preferred"] is True
    assert pw.preference(paired(0.01, 0.0, -0.1, -0.3))["a_overall_lower"] is False
    assert pw.preference(paired(-0.01, 0.0, 0.0, -0.3))["weighted_preferred"] is False      # equality fails clause (b)
    assert pw.preference(paired(-0.01, 0.02, -0.1, -0.3))["c_bulk_band_no_worse"] is False
    assert pw.preference(paired(-0.01, 0.0, -0.1, -0.3))["c_bulk_band_no_worse"] is True
    assert pw.preference(paired(None, 0.0, -0.1, -0.3))["weighted_preferred"] is False


def test_run_needs_authorization_and_no_sealed_test_file_is_referenced():
    class A:
        authorize_inference = False

    with pytest.raises(pw.WStop):
        pw.run_weighted(A())
    source = inspect.getsource(pw)
    assert "structures_test" not in source and "structures-test" not in source and "compounds.csv" not in source
    assert "authorize-test-scoring" not in source
