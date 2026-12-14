"""Tests for the D061 calibration comparison (ppb_calibrated pure parts).

No checkpoints, no chemprop, no real encoder; the encoder path is the unchanged `sub_run` machinery, exercised by the
one-member timing run.
"""
from __future__ import annotations

import inspect
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import ppb_calibrated as pc  # noqa: E402
import ppb_weighted as pw  # noqa: E402

EDGES = [90.0, 99.0, 99.9]


def make_train(n_groups=40, per_group=3, seed=0):
    """Structures with compounds in groups; two structures share a compound in every 5th compound."""
    rng = np.random.default_rng(seed)
    train, compounds, cid = [], {}, 0
    for g in range(n_groups):
        for _ in range(per_group):
            c = f"c{cid}"
            compounds[c] = {"group": f"g{g}"}
            train.append({"compound_id": c, "ik": f"ik{cid}"})
            if cid % 5 == 0:
                train.append({"compound_id": c, "ik": f"ik{cid}b"})
            cid += 1
    return train, compounds, rng


def test_inner_folds_cover_training_compounds_with_whole_groups_and_all_folds():
    train, compounds, _ = make_train()
    ids = {s["compound_id"] for s in train}
    a = pc.inner_folds(compounds, ids, 123)
    assert set(a) == ids and set(a.values()) == {1, 2, 3, 4, 5}
    by_group = {}
    for cid, f in a.items():
        by_group.setdefault(compounds[cid]["group"], set()).add(f)
    assert all(len(v) == 1 for v in by_group.values())
    assert a == pc.inner_folds(compounds, ids, 123)                  # deterministic
    assert a != pc.inner_folds(compounds, ids, 124)                  # seed matters


def test_inner_folds_use_only_the_training_partition_so_outer_validation_groups_are_never_assigned():
    train, compounds, _ = make_train()
    outer_val = {f"c{i}" for i in range(0, 6)}                       # whole groups g0 and g1
    train_ids = {s["compound_id"] for s in train} - outer_val
    a = pc.inner_folds(compounds, train_ids, 7)
    assert not (set(a) & outer_val)
    assert not ({compounds[c]["group"] for c in a} & {compounds[c]["group"] for c in outer_val})


def test_inner_folds_stop_on_empty_input_or_too_few_groups():
    with pytest.raises(pc.CStop):
        pc.inner_folds({}, set(), 1)
    compounds = {f"c{i}": {"group": f"g{i % 3}"} for i in range(12)}   # 3 groups cannot fill 5 folds
    with pytest.raises(pc.CStop):
        pc.inner_folds(compounds, set(compounds), 1)


def test_oof_predicts_every_row_once_from_models_that_never_saw_its_fold_or_group():
    train, compounds, rng = make_train()
    ids = {s["compound_id"] for s in train}
    a = pc.inner_folds(compounds, ids, 5)
    x = rng.normal(size=(len(train), 3))
    y = rng.normal(size=len(train))
    fold = np.array([a[s["compound_id"]] for s in train])
    seen = []

    def fit_predict(xf, yf, xp):
        seen.append((xf.copy(), xp.copy()))
        return np.full(len(xp), float(yf.mean()))

    p, ifold = pc.inner_oof(train, a, x, y, fit_predict)
    assert np.array_equal(ifold, fold) and np.isfinite(p).all() and len(seen) == 5
    for f, (xf, xp) in zip(range(1, 6), seen):
        assert len(xp) == int((fold == f).sum()) and len(xf) == int((fold != f).sum())
        fit_rows = {tuple(r) for r in xf}
        assert not (fit_rows & {tuple(r) for r in xp})               # held-out features never in the fit set
    for f in range(1, 6):                                            # each row's prediction equals its fit's training mean
        assert np.allclose(p[fold == f], y[fold != f].mean())
    held_groups = {compounds[s["compound_id"]]["group"] for s, f in zip(train, fold) if f == 1}
    fit_groups = {compounds[s["compound_id"]]["group"] for s, f in zip(train, fold) if f != 1}
    assert not (held_groups & fit_groups)


def test_oof_stops_on_an_empty_inner_fold_or_nonfinite_predictions():
    train, compounds, rng = make_train()
    a = {s["compound_id"]: 1 for s in train}                         # everything in fold 1
    x, y = rng.normal(size=(len(train), 2)), rng.normal(size=len(train))
    with pytest.raises(pc.CStop):
        pc.inner_oof(train, a, x, y, lambda xf, yf, xp: np.zeros(len(xp)))
    good = pc.inner_folds(compounds, {s["compound_id"] for s in train}, 3)
    with pytest.raises(pc.CStop):
        pc.inner_oof(train, good, x, y, lambda xf, yf, xp: np.full(len(xp), np.nan))


def test_calibration_recovers_a_known_line_and_identity_is_a_no_op():
    p = np.linspace(-3, -0.2, 50)
    a, b = pc.fit_calibration(p, 0.5 + 1.4 * p)
    assert (a, b) == pytest.approx((0.5, 1.4))
    a0, b0 = pc.fit_calibration(p, p)
    assert (a0, b0) == pytest.approx((0.0, 1.0)) and np.allclose(pc.apply_calibration(p, a0, b0), p)
    assert pc.apply_calibration([0.0, -1.0], 0.5, 1.4) == pytest.approx([0.5, -0.9])


def test_calibration_matches_numpy_least_squares_on_noisy_data():
    rng = np.random.default_rng(4)
    p = rng.normal(-1.5, 0.6, 200)
    y = 0.3 + 1.2 * p + rng.normal(scale=0.4, size=200)
    a, b = pc.fit_calibration(p, y)
    slope, intercept = np.polyfit(p, y, 1)
    assert (a, b) == pytest.approx((intercept, slope))


def test_calibration_stops_on_nonpositive_slope_constant_input_nonfinite_or_too_few_points():
    p = np.linspace(-3, -0.2, 20)
    for bad in (-p, np.zeros(20)):
        with pytest.raises(pc.CStop):
            pc.fit_calibration(p, bad)                                # negative slope; zero slope
    with pytest.raises(pc.CStop):
        pc.fit_calibration(np.full(20, -1.0), p)                      # no variance in predictions
    with pytest.raises(pc.CStop):
        pc.fit_calibration(np.array([-1.0, np.nan, -2.0, -3.0]), np.arange(4.0))
    with pytest.raises(pc.CStop):
        pc.fit_calibration(np.array([-1.0, -2.0]), np.array([-1.0, -2.0]))


def test_signed_bands_and_tail_counts_are_hand_checkable():
    pb = [50.0, 95.0, 99.5, 99.95, 99.96]
    y = [-0.3, -1.3, -2.3, -3.3, -3.3]
    p = [-0.1, -1.3, -1.2, -2.2, -3.3]
    signed = pc.band_signed(pb, y, p, EDGES)
    assert signed[0] == pytest.approx(0.2) and signed[1] == pytest.approx(0.0)
    assert signed[2] == pytest.approx(1.1) and signed[3] == pytest.approx(0.55)
    tc = pc.tail_counts(pb, y, p, EDGES)
    assert [t["n"] for t in tc] == [1, 1, 1, 2]
    assert tc[2]["ten_x_or_more"] == 1 and tc[2]["within_2x"] == 0
    assert tc[3]["ten_x_or_more"] == 1 and tc[3]["within_2x"] == 1
    assert tc[1]["within_2x"] == 1 and tc[1]["median_fold_error"] == pytest.approx(1.0)
    empty = pc.band_signed([50.0], [-0.3], [-0.2], EDGES)
    assert empty[3] is None


def test_structure_level_averages_each_structure_over_its_members():
    rows = [{"ik": "a", "pb": "99.95", "y": "-3.3", "u": "-2.0", "c": "-2.6"},
            {"ik": "a", "pb": "99.95", "y": "-3.3", "u": "-2.4", "c": "-3.0"},
            {"ik": "b", "pb": "50.0", "y": "-0.3", "u": "-0.5", "c": "-0.4"}]
    pb, y, pu, pcal = pc.structure_level(rows, "u", "c")
    assert pb.tolist() == [99.95, 50.0] and pu.tolist() == pytest.approx([-2.2, -0.5])
    assert pcal.tolist() == pytest.approx([-2.8, -0.4])


def test_paired_rule_is_the_d060_rule_applied_to_calibrated_minus_uncalibrated():
    def mk(m):
        return {"mean": m, "sd": 0.1, "n_defined": 75, "n_undefined": 0, "members_better": 40}

    good = {"overall": mk(-0.01), "bands": {0: mk(0.0), 1: mk(0.0), 2: mk(-0.1), 3: mk(-0.3)}}
    bad = {"overall": mk(-0.01), "bands": {0: mk(0.0), 1: mk(0.02), 2: mk(-0.1), 3: mk(-0.3)}}
    assert pw.preference(good)["weighted_preferred"] is True
    assert pw.preference(bad)["c_bulk_band_no_worse"] is False


def test_run_needs_authorization_and_no_sealed_test_file_is_referenced():
    class A:
        authorize_inference = False

    with pytest.raises(pc.CStop):
        pc.run_calibrated(A())
    source = inspect.getsource(pc)
    for banned in ("structures_test", "structures-test", "compounds.csv", "authorize-test-scoring"):
        assert banned not in source
    assert pc.INNER_FOLDS == 5
