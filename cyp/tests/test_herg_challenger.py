"""Tests for the D069 hERG challenger module (pure parts and the LightGBM curve fit on synthetic data).

No checkpoints, no chemprop, no real encoder, no real data. The encoder load path and the reference-prediction gate are the
unchanged `sub_run` machinery, covered by the one-member timing run. Nothing here reads a sealed partition.
"""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import herg_challenger as hc  # noqa: E402
import herg_run as hr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
BASE = REPO / "cyp/artifacts/d068_herg/herg_config_v1.json"
CHAL = REPO / "cyp/artifacts/d068_herg/herg_challenger_config_v1.json"


def load(path=CHAL, base=BASE):
    return hc.load_challenger_config(path, td.sha256_file(path), json.load(open(base)))


def test_config_loads_and_rung1_is_arm_c():
    ch = load()
    base = json.load(open(BASE))
    assert hc.lgbm_params(ch, 1) == base["arms"]["C"]["params"]
    assert [r["rung"] for r in ch["rungs"]] == [1, 2, 3]
    p2, p3 = hc.lgbm_params(ch, 2), hc.lgbm_params(ch, 3)
    assert (p2["num_leaves"], p2["max_depth"], p2["min_child_samples"]) == (15, 6, 20)
    assert (p3["num_leaves"], p3["max_depth"], p3["min_child_samples"]) == (31, 6, 20)
    for p in (p2, p3):
        assert {k: v for k, v in p.items() if k not in hc.LADDER_KEYS} == ch["fixed"]


def test_config_hash_mismatch_and_rung1_drift_stop(tmp_path):
    with pytest.raises(Exception):
        hc.load_challenger_config(CHAL, "0" * 64, json.load(open(BASE)))
    cfg = json.load(open(CHAL))
    cfg["rungs"][0]["max_depth"] = 5
    bad = tmp_path / "c.json"
    bad.write_text(json.dumps(cfg))
    with pytest.raises(hc.ChallengerStop, match="Rung 1"):
        load(bad)
    cfg = json.load(open(CHAL))
    cfg["fixed"]["learning_rate"] = 0.05
    bad.write_text(json.dumps(cfg))
    with pytest.raises(hc.ChallengerStop, match="Fixed setting"):
        load(bad)


def test_inner_fold_ids():
    assert hc.inner_fold_ids({"a": 1, "b": 2, "c": 3, "d": 4, "e": 5}, 3) == [1, 2, 4, 5]
    with pytest.raises(hc.ChallengerStop):
        hc.inner_fold_ids({"a": 1, "b": 2}, 1)


def test_select_rung_ties_go_to_lower():
    assert hc.select_rung({1: 0.80, 2: 0.80, 3: 0.79}) == 1
    assert hc.select_rung({1: 0.80, 2: 0.81, 3: 0.81}) == 2
    assert hc.select_rung({1: 0.80, 2: 0.79, 3: 0.83}) == 3
    with pytest.raises(hc.ChallengerStop):
        hc.select_rung({1: 0.8, 2: None})


def test_cutoff_at_fpr_and_call_rates():
    y = np.array([0] * 10 + [1] * 4)
    s = np.concatenate([np.linspace(0.1, 0.55, 10), [0.9, 0.8, 0.52, 0.3]])
    cut = hc.cutoff_at_fpr(s, y, 0.2)          # at most 2 of 10 negatives flagged
    r = hc.call_rates(s, y, cut)
    assert r["fp"] <= 2 and r["fpr"] <= 0.2
    # one more flagged negative would break the limit: lowering the cutoff to the next negative flags 3
    assert hc.call_rates(s, y, np.sort(s[y == 0])[::-1][2] - 1e-9)["fp"] == 3
    assert r["tp"] == 3 and r["recall"] == 0.75
    assert hc.cutoff_at_fpr(s, y, 1.0) == float("-inf")
    with pytest.raises(hc.ChallengerStop):
        hc.cutoff_at_fpr(np.array([0.5]), np.array([1]), 0.1)


def test_cutoff_uses_only_scores_given():
    """The cutoff depends only on the arrays passed; changing outer labels cannot move it."""
    rng = np.random.default_rng(0)
    s, y = rng.random(200), rng.integers(0, 2, 200)
    assert hc.cutoff_at_fpr(s, y, 0.1163) == hc.cutoff_at_fpr(s.copy(), y.copy(), 0.1163)


def test_fit_with_curves_matches_arm_c_fit_and_logs_every_round():
    pytest.importorskip("lightgbm")
    rng = np.random.default_rng(1)
    x = rng.normal(size=(300, 12))
    y = (x[:, 0] + 0.5 * rng.normal(size=300) > 0).astype(int)
    xv = rng.normal(size=(120, 12))
    yv = (xv[:, 0] + 0.5 * rng.normal(size=120) > 0).astype(int)
    xt = rng.normal(size=(50, 12))
    params = dict(json.load(open(BASE))["arms"]["C"]["params"], n_estimators=40)
    ref = ta.fit_head({"kind": "lgbm_embedding", "params": params}, x, y, 7, 1, {})["predict"](xt)
    with_val = hc.fit_with_curves(params, x, y, xv, yv, 7, 1)
    no_val = hc.fit_with_curves(params, x, y, None, None, 7, 1)
    assert np.array_equal(with_val["predict"](xt), ref)         # eval sets do not change the model
    assert np.array_equal(no_val["predict"](xt), ref)
    for key in (("train", "binary_logloss"), ("train", "average_precision"),
                ("valid", "binary_logloss"), ("valid", "average_precision")):
        assert len(with_val["curves"][key]) == 40
    assert ("valid", "binary_logloss") not in no_val["curves"]
    rows = hc.curve_rows(5, 2, "inner3", with_val["curves"])
    assert len(rows) == 40 and rows[0]["round"] == 1 and rows[-1]["round"] == 40 and rows[0]["valid_logloss"] != ""
    assert hc.curve_rows(5, 2, "outer", no_val["curves"])[0]["valid_logloss"] == ""


def test_fit_with_curves_stops_on_bad_inputs():
    params = dict(json.load(open(BASE))["arms"]["C"]["params"], n_estimators=5)
    x = np.zeros((10, 3))
    with pytest.raises(hc.ChallengerStop):
        hc.fit_with_curves(params, x, np.zeros(10, dtype=int), None, None, 0, 1)
    with pytest.raises(hc.ChallengerStop):
        hc.fit_with_curves(params, x, np.array([0, 1] * 5), None, None, 0, 0)
    with pytest.raises(ta.ArmError):
        hc.fit_with_curves(dict(params, random_state=1), x, np.array([0, 1] * 5), None, None, 0, 1)


def test_reproduction_diff():
    assert hc.reproduction_diff(["a", "b"], [0.5, 0.25], {"a": 0.5, "b": 0.25 + 1e-7}) == pytest.approx(1e-7)
    with pytest.raises(hc.ChallengerStop):
        hc.reproduction_diff(["a"], [0.5], {"a": 0.5, "b": 0.2})


def test_paired_bootstrap_degenerate_cases():
    # two members; structures 0..5; groups 0,0,1,1,2,2
    groups = np.array([0, 0, 1, 1, 2, 2])
    idx = [np.array([0, 2, 4]), np.array([1, 3, 5])]
    same = hc.paired_bootstrap(idx, [[1, 1, 0], [1, 0, 1]], [[1, 1, 0], [1, 0, 1]], groups, 6, 200, 1, 0.95)
    assert same["low"] == 0 and same["high"] == 0
    better = hc.paired_bootstrap(idx, [[1, 1, 1], [1, 1, 1]], [[0, 0, 0], [0, 0, 0]], groups, 6, 200, 1, 0.95)
    assert better["low"] == 1.0 and better["high"] == 1.0
    again = hc.paired_bootstrap(idx, [[1, 1, 1], [1, 1, 1]], [[0, 0, 0], [0, 0, 0]], groups, 6, 200, 1, 0.95)
    assert again == better


def _wr():
    return json.load(open(CHAL))["win_rule"]


def _a(gain=0.03, low=0.01, fpr=0.0, reps=5):
    return {"mean_recall_gain": gain, "bootstrap": {"low": low}, "mean_fpr_excess": fpr, "n_positive_repetitions": reps}


def test_win_rule_all_conditions():
    wr = _wr()
    assert hc.evaluate_win_rule(wr, _a(), 0.03, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(gain=0.015), 0.03, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(low=-0.001), 0.03, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(fpr=0.02), 0.03, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(reps=3), 0.03, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(), 0.01, 0.846, 0.846)["challenger_wins"]
    assert not hc.evaluate_win_rule(wr, _a(), 0.03, 0.835, 0.846)["challenger_wins"]
    assert hc.evaluate_win_rule(wr, _a(), 0.03, 0.842, 0.846)["challenger_wins"]


def test_pooled_scores_mean_over_holdouts():
    ik_index = {"a": 0, "b": 1}
    d1 = {"member": {"cell_index": 1}, "ik_val": ["a"], "outer": np.array([[0.2], [0.4], [0.6]])}
    d2 = {"member": {"cell_index": 2}, "ik_val": ["a", "b"], "outer": np.array([[0.4, 0.1], [0.5, 0.2], [0.8, 0.3]])}
    out = hc.pooled_scores([d1, d2], {1: 1, 2: 3}, ik_index, 2)
    assert out[0] == pytest.approx((0.2 + 0.8) / 2) and out[1] == pytest.approx(0.3)
    with pytest.raises(hc.ChallengerStop):
        hc.pooled_scores([d1], {1: 1}, ik_index, 2)


def test_subgroup_counts():
    labels = np.array([1, 1, 1, 0, 1])
    mask = np.array([True, True, False, True, True])
    flags = {"C_saved": np.array([True, False, True, True, False])}
    out = hc.subgroup_counts(flags, labels, mask)
    assert out["blockers"] == 3 and out["C_saved"] == {"misses": 2, "miss_rate": 2 / 3}


def test_ladder_comparison_a_uses_inner_for_cutoff_and_outer_for_evaluation():
    rng = np.random.default_rng(3)
    y_tr, y_val = rng.integers(0, 2, 400), rng.integers(0, 2, 100)
    inner = np.vstack([rng.random(400), rng.random(400), rng.random(400)])
    outer = np.vstack([rng.random(100), rng.random(100), rng.random(100)])
    ik_val = [f"s{i}" for i in range(100)]
    d = {"member": {"cell_index": 7, "repetition": 1, "fold": 1}, "y_train": y_tr, "y_val": y_val, "inner": inner,
         "outer": outer, "ik_val": ik_val}
    idx = {"index": {k: i for i, k in enumerate(ik_val)}}
    comp = hc.ladder_comparison_a([d], None, idx, {7: 3}, 0.1163)
    row = comp["per_member"][0]
    assert row["challenger_cutoff"] == hc.cutoff_at_fpr(inner[2], y_tr, 0.1163)
    assert row["rung1_cutoff"] == hc.cutoff_at_fpr(inner[0], y_tr, 0.1163)
    flat = copy.deepcopy(d)
    flat["y_val"] = 1 - y_val                       # outer labels change the evaluation, never the cutoff
    row2 = hc.ladder_comparison_a([flat], None, idx, {7: 3}, 0.1163)["per_member"][0]
    assert row2["challenger_cutoff"] == row["challenger_cutoff"]
    assert row2["challenger_recall"] != row["challenger_recall"] or row2["challenger_fpr"] != row["challenger_fpr"]


def test_member_dir_roundtrip_and_tamper(tmp_path):
    z = tmp_path / "cell_001"
    z.mkdir()
    np.savez(z / "arrays.npz", ik_train=np.array(["a"]), y_train=np.array([1]), inner=np.zeros((3, 1)),
             ik_val=np.array(["b"]), y_val=np.array([0]), outer=np.zeros((3, 1)))
    (z / "curves.csv").write_text("x\n")
    info = {"member": {"cell_index": 1}, "arrays_sha256": td.sha256_file(z / "arrays.npz"),
            "curves_sha256": td.sha256_file(z / "curves.csv")}
    (z / "member.json").write_text(json.dumps(info))
    assert hc.load_member_dir(z)["ik_val"] == ["b"]
    (z / "curves.csv").write_text("tampered\n")
    with pytest.raises(hc.ChallengerStop, match="curves.csv"):
        hc.load_member_dir(z)


def test_run_requires_authorization(tmp_path):
    class A:
        authorize_inference = False

    with pytest.raises(hc.ChallengerStop, match="not authorized"):
        hc.run_run(A())


def test_sealed_files_only_inside_authorized_test_mode():
    import inspect

    for fn in (hc.run_run, hc.run_summarize, hc.load_head, hc.recompute_cutoff, hc.load_challenger_config):
        src = inspect.getsource(fn)
        for banned in ("structures_holdout", "external_test", "EXTERNALS", "SEALED_NAMES", "authorize_sealed"):
            assert banned not in src, (fn.__name__, banned)
    test_src = inspect.getsource(hc.run_test)
    assert test_src.index("authorize_sealed_scoring") < test_src.index("hd.read_structures")


HEAD = REPO / "cyp/artifacts/d068_herg/herg_head_rung3_v1.json"
TABLE = REPO / "analysis/herg_001_challenger_threshold_20261216/rung3_threshold_table.csv"


def _head_args(tmp_path, mutate=None, table=TABLE):
    cfg = json.loads(HEAD.read_text())
    if mutate:
        mutate(cfg)
    path = tmp_path / "head.json"
    path.write_text(json.dumps(cfg))
    return path, td.sha256_file(path), table, td.sha256_file(table)


def _rows(tmp_path):
    rows = [{"cutoff": 0.9, "flagged": 10, "tp": 10, "fp": 0, "fn": 90, "tn": 100, "precision": 1.0, "recall": 0.10, "fpr": 0.0},
            {"cutoff": 0.8, "flagged": 600, "tp": 520, "fp": 80, "fn": 0, "tn": 0, "precision": 520 / 600, "recall": 0.52, "fpr": 0.1},
            {"cutoff": 0.7, "flagged": 700, "tp": 595, "fp": 105, "fn": 0, "tn": 0, "precision": 0.85, "recall": 0.52, "fpr": 0.2},
            {"cutoff": 0.6, "flagged": 800, "tp": 600, "fp": 200, "fn": 0, "tn": 0, "precision": 0.75, "recall": 0.60, "fpr": 0.3}]
    return [{k: repr(v) for k, v in r.items()} for r in rows]


def test_recompute_cutoff_rules():
    rows = _rows(None)
    assert hc.recompute_cutoff(rows, 0.85, 500)["cutoff"] == 0.7        # recall tie (0.52): lowest cutoff wins
    assert hc.recompute_cutoff(rows, 0.85, 650)["cutoff"] == 0.7
    assert hc.recompute_cutoff(rows, 0.99, 5)["cutoff"] == 0.9
    with pytest.raises(hc.ChallengerStop, match="No cutoff qualifies"):
        hc.recompute_cutoff(rows, 0.99, 500)


@pytest.mark.skipif(not (TABLE.exists() and HEAD.exists()), reason="needs the dev threshold table and head config")
def test_head_config_loads_and_recomputes_frozen_cutoff(tmp_path):
    ch = load()
    head = hc.load_head(*_head_args(tmp_path)[:2], ch, *_head_args(tmp_path)[2:])
    assert head["threshold"]["value"] == 0.616494325213164
    assert head["head"]["params"] == hc.lgbm_params(ch, 3)


@pytest.mark.skipif(not (TABLE.exists() and HEAD.exists()), reason="needs the dev threshold table and head config")
def test_head_config_refusals(tmp_path):
    ch = load()

    def refuses(mutate, match):
        a = _head_args(tmp_path, mutate)
        with pytest.raises(hc.ChallengerStop, match=match):
            hc.load_head(a[0], a[1], ch, a[2], a[3])

    refuses(lambda c: c["head"]["params"].update(max_depth=5), "differ from rung 3")
    refuses(lambda c: c["head"].update(rung=2), "rung 3")
    refuses(lambda c: c["threshold"].update(value=0.6335750873333333), "recomputed")
    refuses(lambda c: c["threshold"].update(min_flagged=4000), "No cutoff qualifies|recomputed")
    refuses(lambda c: c["threshold"].update(precision_floor=0.80), "recomputed")
    refuses(lambda c: c["threshold"].update(status="draft"), "frozen cutoff")
    refuses(lambda c: c["threshold"].update(table_sha256="0" * 64), "different dev table")
    a = _head_args(tmp_path)
    with pytest.raises(Exception):
        hc.load_head(a[0], "1" * 64, ch, a[2], a[3])


def test_test_mode_requires_both_authorizations():
    class A:
        authorize_inference = True
        authorize_sealed_scoring = False
        timing_only_cell = None

    with pytest.raises(hc.ChallengerStop, match="authorize-sealed-scoring"):
        hc.run_test(A())

    class B(A):
        authorize_sealed_scoring = True
        timing_only_cell = 0

    with pytest.raises(hc.ChallengerStop, match="never touches sealed"):
        hc.run_test(B())

    class C(A):
        authorize_inference = False

    with pytest.raises(hc.ChallengerStop, match="not authorized"):
        hc.run_test(C())


def test_sealed_ensemble_report_separates_partitions():
    import herg_run as hr2

    rng = np.random.default_rng(5)
    sealed, ps = {}, []
    for name, n in zip(hr2.SEALED_NAMES, (40, 12, 12, 30)):
        y = np.array([i % 2 for i in range(n)])
        sealed[name] = [{"ik": f"{name}{i}", "labels": {"HERG": int(y[i])}, "slice": "unknown", "in_pool": 0,
                         "in_train_block": i % 3 == 0 and name != "holdout"} for i in range(n)]
        ps.append(np.clip(0.3 + 0.4 * y + 0.1 * rng.normal(size=n), 0, 1))
    mean_p = np.concatenate(ps)
    stack = np.vstack([mean_p, mean_p])
    rep = hc.sealed_ensemble_report(sealed, mean_p, stack, 0.5, (0.05,))
    assert list(rep) == list(hr2.SEALED_NAMES)
    assert rep["holdout"]["ensemble"]["n"] == 40 and rep["external_test_III"]["ensemble"]["n"] == 30
    assert rep["holdout"]["member_auprc"]["n_defined"] == 2
