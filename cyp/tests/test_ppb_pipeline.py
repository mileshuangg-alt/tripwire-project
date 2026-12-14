"""Tests for the D059 PPB pipeline modules (ppb_data, ppb_head, ppb_run pure parts).

No checkpoints, no chemprop, no real encoder. The encoder load path, the embedding step and the reference-prediction
gate are NOT covered here; they are the unchanged `sub_run` machinery, covered by the timing run on one real member.
RDKit is not needed: structure keys are injected through a fake info function.
"""
from __future__ import annotations

import inspect
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import ppb_data as pd  # noqa: E402
import ppb_head as ph  # noqa: E402
import ppb_run as pr  # noqa: E402
import sub_data as sd  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d059_ppb/ppb_config_v1.json"
RANGE = (10.0, 99.95)


def fake_info(smiles):
    """'<14-char connectivity>/<stereo>/<scaffold>' -> keys; 'bad' does not parse."""
    if smiles == "bad":
        return None
    conn, stereo, scaffold = smiles.split("/")
    return {"ik": f"{conn}-{stereo}", "ik14": conn, "scaffold": scaffold}


def conn(i):
    return f"C{i:013d}"


def row(i, stereo="a", scaffold="S0", pb=90.0, name=None):
    return {"name": name or f"n{i}{stereo}", "SMILES": f"{conn(i)}/{stereo}/{scaffold}", "pb": pb, "source": "t"}


def make_structures(n=300, ceiling_pb=99.95):
    rows = []
    for i in range(n):
        scaffold = "BIG" if i % 5 == 0 else ("" if i % 7 == 0 else f"S{i % 40}")
        rows.append(row(i, scaffold=scaffold, pb=50.0 + (i % 50)))
        if i % 25 == 0:
            rows.append(row(i, stereo="b", scaffold=scaffold, pb=50.0 + (i % 50)))
    rows.append(row(900, pb=99.95))
    kept, _ = pd.build_table(rows, fake_info)
    return pd.build_structures(kept, frozenset(), ceiling_pb)


def write_source(path, lines):
    path.write_text("Drug_ID\tDrug\tY\tSpecies\n" + "".join(f'"{a}"\t"{b}"\t{c}\t"{d}"\n' for a, b, c, d in lines))


# ----------------------------------------------------------------------------- target transform
def test_fu_and_log10_fu_from_percent_bound():
    assert pd.fu_from_percent_bound(95.0) == pytest.approx(0.05)
    assert pd.log10_fu(90.0) == pytest.approx(-1.0)
    assert pd.log10_fu(99.95) == pytest.approx(math.log10(0.0005))
    assert pd.percent_bound_from_log10_fu([-1.0, math.log10(0.0005)]) == pytest.approx([90.0, 99.95])
    with pytest.raises(pd.PpbDataError):
        pd.log10_fu(100.0)


def test_there_is_no_floor_or_clip_in_the_transform():
    source = inspect.getsource(pd.log10_fu) + inspect.getsource(pd.fu_from_percent_bound)
    assert "clip" not in source and "max(" not in source and "floor" not in source.replace("floored", "")


# ------------------------------------------------------------------------------ source and hygiene
def test_reader_keeps_human_rows_only_and_counts_species(tmp_path):
    path = tmp_path / "p.tab"
    write_source(path, [("a", "C", 90.0, "Homo sapiens"), ("b", "CC", 50.5, "Rattus norvegicus"),
                        ("c", "CCC", 99.95, "Homo sapiens")])
    rows, counts = pd.read_ppb_rows(path, RANGE)
    assert [r["name"] for r in rows] == ["a", "c"] and [r["pb"] for r in rows] == [90.0, 99.95]
    assert counts == {"source_rows": 3, "by_species": {"Homo sapiens": 2, "Rattus norvegicus": 1}, "non_human_dropped": 1}


def test_reader_stops_on_a_value_outside_the_defined_range_or_not_numeric(tmp_path):
    path = tmp_path / "p.tab"
    for bad in (9.9, 99.96, 100.0, -1.0):
        write_source(path, [("a", "C", 90.0, "Homo sapiens"), ("b", "CC", bad, "Mus musculus")])
        with pytest.raises(pd.PpbDataError):
            pd.read_ppb_rows(path, RANGE)
    path.write_text("Drug_ID\tDrug\tY\tSpecies\na\tC\tnan?\tHomo sapiens\n")
    with pytest.raises(pd.PpbDataError):
        pd.read_ppb_rows(path, RANGE)


def test_unparseable_duplicates_and_different_values_are_counted():
    rows = [row(1, pb=90.0), row(1, pb=90.0, name="dup"), row(2, pb=80.0), row(2, pb=85.0, name="conf"),
            row(3, pb=70.0), {"name": "x", "SMILES": "bad", "pb": 60.0, "source": "t"}]
    kept, drops = pd.build_table(rows, fake_info)
    assert sorted(r["ik14"] for r in kept) == [conn(1), conn(3)]
    assert drops[pd.DROP_UNPARSEABLE] == {"n": 1}
    assert drops[pd.DROP_DUPLICATE] == {"n": 1}
    assert drops[pd.DROP_CONFLICT] == {"n": 2}


def test_ceiling_rows_are_kept_and_flagged_and_the_target_is_log10_fu():
    structures, _ = make_structures(30)
    ceil = [s for s in structures if s["ceiling"] == 1]
    assert [s["pb"] for s in ceil] == [99.95]
    assert ceil[0]["labels"][pd.ENDPOINT] == pytest.approx(math.log10(0.0005))
    assert all(s["ceiling"] == 0 for s in structures if s["pb"] < 99.95)


def test_stereoisomers_share_a_compound_group_and_acyclic_is_singleton():
    kept, _ = pd.build_table([row(1, "a", "S1", 90.0), row(1, "b", "S1", 80.0), row(2, "a", "", 70.0), row(3, "a", "", 60.0)],
                             fake_info)
    structures, compounds = pd.build_structures(kept)
    assert len(structures) == 4 and len(compounds) == 3
    assert compounds[conn(1)]["group"] == "S1" and len(compounds[conn(1)]["structures"]) == 2
    assert compounds[conn(2)]["group"] != compounds[conn(3)]["group"]


def test_pool_overlap_is_flagged_by_connectivity_block_and_removes_nothing():
    kept, _ = pd.build_table([row(1), row(2), row(3)], fake_info)
    structures, compounds = pd.build_structures(kept, {conn(2)})
    assert len(structures) == 3
    assert {s["compound_id"]: s["in_pool"] for s in structures} == {conn(1): 0, conn(2): 1, conn(3): 0}


def test_source_in_config_matches_the_pinned_file_and_counts_when_present():
    cfg = json.loads(CONFIG.read_text())
    folder = REPO / "cyp/data/tdc_ppbr_astrazeneca_2026-12-12"
    if not (folder / "ppbr_az.tab").is_file():
        pytest.skip("source folder is not present")
    src = cfg["sources"]["ppb"]
    assert td.sha256_file(folder / src["file"]) == src["sha256"]
    rows, counts = pd.read_ppb_rows(folder / src["file"], cfg["target"]["defined_range_percent_bound"])
    assert counts["source_rows"] == src["rows"] and len(rows) == src["human_rows"]
    assert counts["by_species"]["Homo sapiens"] == src["human_rows"]
    assert max(r["pb"] for r in rows) == 99.95 and sum(1 for r in rows if r["pb"] >= 99.95) == 4


# ------------------------------------------------------------------------------------- the split
def test_holdout_keeps_groups_whole_large_groups_in_dev_and_no_labels_are_used():
    _, compounds = make_structures()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    groups = sd.group_members(compounds)
    for members in groups.values():
        inside = [m in test for m in members]
        assert all(inside) or not any(inside)
    assert not any(m in test for m in groups["BIG"])
    for fn in (sd.assign_test, sd.assign_dev_folds, sd.inner_split):
        assert not set(inspect.signature(fn).parameters) & {"structures", "labels", "label"}


def test_split_is_unchanged_when_every_target_changes():
    structures, compounds = make_structures()
    base = sd.assign_test(compounds, 0.2, 8, seed=7)
    for st in structures:
        st["labels"][pd.ENDPOINT] = -st["labels"][pd.ENDPOINT]
    assert sd.assign_test(compounds, 0.2, 8, seed=7) == base


def test_dev_folds_cover_every_dev_compound_and_an_empty_fold_stops():
    structures, compounds = make_structures()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    dev_ids = set(compounds) - test
    folds = sd.assign_dev_folds(compounds, dev_ids, 5, 5, 100)
    assert set(folds) == {1, 2, 3, 4, 5} and all(set(a) == dev_ids for a in folds.values())
    dev = [s for s in structures if s["compound_id"] in dev_ids]
    rows = pd.fold_support(dev, folds, 5)
    assert len(rows) == 25 and pd.check_fold_support(rows) == []
    assert sum(r["validation"] for r in rows if r["repetition"] == 1) == len(dev)
    rows[0] = dict(rows[0], validation=0)
    assert pd.check_fold_support(rows) == [rows[0]]


def test_structure_tables_round_trip_and_a_wrong_target_stops(tmp_path):
    structures, _ = make_structures(40)
    path = tmp_path / "s.csv"
    td.write_csv_exclusive(path, pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in structures])
    back = pd.read_structures(path)
    assert [s["ik"] for s in back] == [s["ik"] for s in structures]
    assert [s["labels"] for s in back] == [s["labels"] for s in structures]
    assert [s["ceiling"] for s in back] == [s["ceiling"] for s in structures]
    bad = [dict(pd.structure_record(s)) for s in structures]
    bad[0][pd.ENDPOINT] = repr(0.123)
    path2 = tmp_path / "bad.csv"
    td.write_csv_exclusive(path2, pd.STRUCTURE_COLUMNS, bad)
    with pytest.raises(pd.PpbDataError):
        pd.read_structures(path2)


# ------------------------------------------------------------------------------------- metrics
def test_regression_metrics_known_values():
    y, p = np.array([-1.0, -2.0, -3.0, -4.0]), np.array([-1.5, -2.0, -2.0, -4.5])
    m = pd.regression_metrics(y, p)
    assert m["n"] == 4 and m["mae"] == pytest.approx(0.5) and m["bias"] == pytest.approx(0.0)
    assert m["rmse"] == pytest.approx(math.sqrt((0.25 + 0 + 1 + 0.25) / 4))
    assert m["r2"] == pytest.approx(1 - 1.5 / 5.0)
    assert m["spearman"] == pytest.approx(4.5 / math.sqrt(22.5))     # ranks [4,3,2,1] vs [4,2.5,2.5,1] (a tie)
    assert pd.regression_metrics([], [])["mae"] is None
    assert pd.regression_metrics([1.0, 1.0, 1.0], [1.0, 2.0, 3.0])["spearman"] is None
    with pytest.raises(pd.PpbDataError):
        pd.regression_metrics([1.0], [float("nan")])


def test_fu_scale_errors_show_what_a_small_log_error_means_for_highly_bound_compounds():
    # measured 99.9 percent bound (fu 0.001) predicted at 99.0 (fu 0.01): a 10-fold error, fu error 0.009
    y, p = np.array([math.log10(0.001)]), np.array([math.log10(0.01)])
    fu = pd.fu_metrics(y, p)
    assert fu["median_fold_error"] == pytest.approx(10.0) and fu["mae_fu"] == pytest.approx(0.009)
    assert pd.regression_metrics(y, p)["mae"] == pytest.approx(1.0)
    # measured 50 percent bound (fu 0.5) predicted at fu 0.55: tiny fu error and a 1.1-fold error
    y2, p2 = np.array([math.log10(0.5)]), np.array([math.log10(0.55)])
    assert pd.fu_metrics(y2, p2)["mae_fu"] == pytest.approx(0.05)
    assert pd.fu_metrics(y2, p2)["median_fold_error"] == pytest.approx(1.1)
    assert pd.fu_metrics([], [])["mae_fu"] is None


def test_bins_follow_the_config_edges_and_cover_every_value_once():
    edges = json.loads(CONFIG.read_text())["reporting"]["bins_percent_bound"]
    assert pd.bin_labels(edges) == ["<90", "90-<99", "99-<99.9", ">=99.9"]
    assert [pd.bin_of(v, edges) for v in (11.0, 89.99, 90.0, 98.99, 99.0, 99.89, 99.9, 99.95)] == [
        "<90", "<90", "90-<99", "90-<99", "99-<99.9", "99-<99.9", ">=99.9", ">=99.9"]
    pb = np.array([50.0, 95.0, 99.5, 99.95, 99.95])
    y = np.log10((100 - pb) / 100)
    rows = pd.bin_report(pb, y, y + 0.1, edges)
    assert [r["n"] for r in rows] == [1, 1, 1, 2] and sum(r["n"] for r in rows) == len(pb)
    assert all(r["mae_log10fu"] == pytest.approx(0.1) for r in rows)
    empty = pd.bin_report(np.array([50.0]), np.array([-0.3]), np.array([-0.3]), edges)
    assert empty[1]["n"] == 0 and empty[1]["mae_log10fu"] is None


# ------------------------------------------------------------------------------ head and arms
def head_cfg():
    return dict(json.loads(CONFIG.read_text())["shared_head"], ffn_hidden_dim=16, max_epochs=30, patience=30,
                head_lr={"init": 5e-3, "peak": 5e-3, "final": 5e-3, "warmup_epochs": 0})


def test_ridge_recovers_a_linear_signal_shrinks_with_l2_and_is_deterministic():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(300, 5))
    y = 0.7 * x[:, 0] - 0.2 * x[:, 1] - 1.0
    small = ph.fit_ridge(x[:200], y[:200], 1e-3)["predict"](x[200:])
    assert np.abs(small - y[200:]).mean() < 0.01
    huge = ph.fit_ridge(x[:200], y[:200], 1e9)["predict"](x[200:])
    assert np.allclose(huge, y[:200].mean(), atol=1e-3)
    assert np.allclose(small, ph.fit_ridge(x[:200], y[:200], 1e-3)["predict"](x[200:]))
    with pytest.raises(ph.PpbHeadError):
        ph.fit_ridge(x, y, 0.0)
    with pytest.raises(ph.PpbHeadError):
        ph.fit_ridge(np.full((4, 2), np.nan), np.zeros(4), 1.0)
    with pytest.raises(ph.PpbHeadError):
        ph.fit_ridge(x[:10], y[:10], 1.0)["predict"](x[:3, :4])


def test_lgbm_regressor_needs_regression_objective_threads_and_is_deterministic():
    pytest.importorskip("lightgbm")
    cfg = json.loads(CONFIG.read_text())
    params = dict(cfg["arms"]["C"]["params"], n_estimators=30)
    rng = np.random.default_rng(1)
    x = rng.normal(size=(200, 6))
    y = x[:, 0] * 0.5
    a = ph.fit_lgbm_regressor(params, x[:150], y[:150], 1, 1)["predict"](x[150:])
    b = ph.fit_lgbm_regressor(params, x[:150], y[:150], 1, 1)["predict"](x[150:])
    assert np.allclose(a, b) and np.corrcoef(a, y[150:])[0, 1] > 0.6
    with pytest.raises(ph.PpbHeadError):
        ph.fit_lgbm_regressor(dict(params, objective="binary"), x, y, 1, 1)
    with pytest.raises(ph.PpbHeadError):
        ph.fit_lgbm_regressor(params, x, y, 1, None)


def test_regression_head_learns_a_simple_signal_and_is_reproducible():
    pytest.importorskip("torch")
    rng = np.random.default_rng(0)
    x = rng.normal(size=(240, 8))
    y = -2.0 + 0.8 * x[:, 0]
    fit = lambda: ph.fit_ppb_head(x[:180], y[:180], x[180:], y[180:], head_cfg(), seed=1)  # noqa: E731
    a, b = fit(), fit()
    p = a["predict"](x[180:])
    assert p.shape == (60,) and np.isfinite(p).all()
    assert np.allclose(p, b["predict"](x[180:]))
    assert pd.regression_metrics(y[180:], p)["mae"] < 0.5 * np.abs(y[180:] - y[:180].mean()).mean()


def toy_members():
    rng = np.random.default_rng(3)
    structures, compounds = make_structures(240)
    emb = {s["SMILES"]: rng.normal(size=6) + 1.5 * s["labels"][pd.ENDPOINT] * np.eye(6)[0] for s in structures}
    return structures, compounds, emb


def test_fit_member_runs_every_arm_and_predicts_on_the_log10_fu_scale():
    pytest.importorskip("torch")
    pytest.importorskip("lightgbm")
    structures, compounds, emb = toy_members()
    train, val = structures[:180], structures[180:]
    cfg = json.loads(CONFIG.read_text())
    cfg["shared_head"] = head_cfg()
    cfg["arms"]["A"]["l2_grid"] = [1.0]
    for arm in ("B", "C"):
        cfg["arms"][arm]["params"] = dict(cfg["arms"][arm]["params"], n_estimators=20)
    emb_lookup = lambda smiles: np.array([emb[s] for s in smiles])  # noqa: E731
    out = pr.fit_member(cfg, {"seed": 1}, train, {"val": val}, emb_lookup, emb_lookup, n_jobs=1, torch_threads=1,
                        compounds=compounds)
    assert set(out) == {"A@1", "B", "C", "D"}
    y = pr.y_of(val)
    baseline = np.abs(y - pr.y_of(train).mean()).mean()
    for lab, fit in out.items():
        p = fit["pred"]["val"]
        assert p.shape == (len(val),) and np.isfinite(p).all()
        assert pd.regression_metrics(y, p)["mae"] < baseline, lab
    only = pr.fit_member(cfg, {"seed": 1}, train, {"val": val}, emb_lookup, emb_lookup, 1, 1, only="C", compounds=compounds)
    assert set(only) == {"C"}


def test_metric_row_reports_both_scales_and_the_flagged_subsets():
    structures, _ = make_structures(30)
    member = {"cell_index": 3, "repetition": 1, "fold": 2, "seed": 9}
    p = pr.y_of(structures) + 0.2
    r = pr.metric_row(member, "B", {"n_train": 100, "detail": "d"}, structures, p, train_mean=-1.0)
    assert r["mae"] == pytest.approx(0.2) and r["mae_fu"] > 0 and r["median_fold_error"] == pytest.approx(10 ** 0.2)
    assert r["n_val_ceiling"] == 1 and r["mae_excl_ceiling"] == pytest.approx(0.2)
    assert r["n_val_excl_pool"] == len(structures) and set(pr.METRIC_COLUMNS) == set(r)


# ---------------------------------------------------------------------------- race summary
def metric(arm, cell, mae):
    r = {f: 0.1 for f in pr.SUMMARY_FIELDS}
    r.update({"cell_index": cell, "arm": arm, "mae": mae})
    return r


def toy_cfg(n_members=2):
    cfg = json.loads(CONFIG.read_text())
    cfg["members"]["n_members"] = n_members
    return cfg


def toy_rows(cfg, means):
    return [metric(lab, c, means.get(lab, 0.9)) for lab in pr.arm_labels(cfg) for c in range(cfg["members"]["n_members"])]


def test_arm_a_takes_its_lowest_mae_l2_and_an_exact_tie_goes_to_the_larger():
    cfg = toy_cfg()
    base = {"A@0.1": 0.5, "A@1": 0.4, "A@10": 0.3, "A@100": 0.3, "A@1000": 0.8, "A@10000": 0.8}
    summary = pr.summarize(toy_rows(cfg, base), cfg)
    assert summary["A"]["l2"] == 100.0 and summary["A"]["label"] == "A@100" and summary["A"]["at_grid_edge"] is False


def test_winner_is_lowest_mean_mae_with_ties_to_the_simpler_arm():
    cfg = toy_cfg()
    tie = pr.summarize(toy_rows(cfg, {"A@100": 0.40, "B": 0.40, "C": 0.50, "D": 0.40}), cfg)
    sel = pr.select_winner(tie, cfg)
    assert sel["winner"] == "A" and sel["selection_biased"] is True
    head = pr.summarize(toy_rows(cfg, {"A@100": 0.50, "B": 0.45, "C": 0.50, "D": 0.30}), cfg)
    assert pr.select_winner(head, cfg)["winner"] == "D"
    cd = pr.summarize(toy_rows(cfg, {"A@100": 0.50, "B": 0.40, "C": 0.40, "D": 0.60}), cfg)
    assert pr.select_winner(cd, cfg)["winner"] == "B"
    ecfp = pr.summarize(toy_rows(cfg, {"A@100": 0.50, "B": 0.20, "C": 0.40, "D": 0.60}), cfg)
    assert pr.select_winner(ecfp, cfg)["winner"] == "B"          # no fine-tune trigger exists whatever wins
    assert not hasattr(pr, "fine_tune_trigger")


def test_summary_stops_on_undefined_mae_or_wrong_member_count():
    cfg = toy_cfg()
    rows = toy_rows(cfg, {})
    bad = [dict(r, mae=None) if (r["arm"], r["cell_index"]) == ("B", 0) else r for r in rows]
    with pytest.raises(pr.PpbStop):
        pr.summarize(bad, cfg)
    with pytest.raises(pr.PpbStop):
        pr.summarize(rows[:-1], cfg)


def test_paired_difference_is_negative_when_the_arm_is_better_than_arm_a():
    cfg = toy_cfg()
    summary = pr.summarize(toy_rows(cfg, {"A@100": 0.5, "B": 0.4}), cfg)
    paired = pr.paired_vs_a(toy_rows(cfg, {"A@100": 0.5, "B": 0.4}), summary)
    assert paired["B"]["mean"] == pytest.approx(-0.1) and paired["B"]["members_better"] == 2


def test_pooled_bin_rows_report_every_arm_label_and_bin():
    edges = [90.0, 99.0, 99.9]
    preds = [{"arm": "B", "pb": repr(pb), "y": f"{math.log10((100 - pb) / 100):.8f}",
              "p": f"{math.log10((100 - pb) / 100) + 0.3:.8f}"} for pb in (50.0, 95.0, 99.5, 99.95)]
    rows = pr.pooled_bin_rows(preds, ["B"], edges)
    assert [r["bin"] for r in rows] == pd.bin_labels(edges) and [r["n"] for r in rows] == [1, 1, 1, 1]
    assert set(rows[0]) == set(pr.BIN_COLUMNS)


# ------------------------------------------------------------------------------ config / guards
def test_config_hash_gate_and_contract_values():
    cfg = pr.load_config(CONFIG, td.sha256_file(CONFIG))
    assert cfg["target"]["transform"] == "log10_fu" and cfg["target"]["defined_range_percent_bound"] == [10.0, 99.95]
    assert cfg["selection"]["metric"] == "mae_log10_fu" and cfg["selection"]["candidate_order"] == ["A", "B", "C", "D"]
    assert cfg["members"]["n_members"] == 75 and "threshold" not in cfg
    assert cfg["reporting"]["bins_percent_bound"] == [90.0, 99.0, 99.9]
    with pytest.raises(pr.PpbStop):
        pr.load_config(CONFIG, "0" * 64)


def test_arm_settings_are_the_regression_counterparts_and_the_split_and_head_are_the_d056_ones():
    cfg = json.loads(CONFIG.read_text())
    pgp = json.loads((REPO / "cyp/artifacts/d056_pgp/pgp_config_v1.json").read_text())
    for arm in ("B", "C"):
        assert cfg["arms"][arm]["params"] == dict(pgp["arms"][arm]["params"], objective="regression")
        assert cfg["arms"][arm]["kind"] == pgp["arms"][arm]["kind"]
    assert cfg["arms"]["A"]["l2_grid"] == pgp["arms"]["A"]["l2_grid"]
    assert cfg["split"] == pgp["split"] and cfg["members"] == pgp["members"]
    for key in ("ffn_hidden_dim", "ffn_num_layers", "dropout", "batch_size", "max_epochs", "patience", "head_lr",
                "inner_validation_fraction"):
        assert cfg["shared_head"][key] == pgp["shared_head"][key]


def test_a_config_with_a_fine_tune_trigger_other_metric_or_binary_objective_is_refused(tmp_path):
    def refused(edit, name):
        raw = json.loads(CONFIG.read_text())
        edit(raw)
        path = tmp_path / name
        path.write_text(json.dumps(raw))
        with pytest.raises(pr.PpbStop):
            pr.load_config(path, td.sha256_file(path))

    refused(lambda r: r.update(fine_tune_trigger="x"), "trigger.json")
    refused(lambda r: r["selection"].update(metric="auprc"), "metric.json")
    refused(lambda r: r["selection"].update(candidate_order=["A", "C", "B", "D"]), "order.json")
    refused(lambda r: r["arms"]["B"]["params"].update(objective="binary"), "objective.json")
    refused(lambda r: r["target"].update(transform="percent_bound"), "transform.json")
    refused(lambda r: r["reporting"].update(bins_percent_bound=[99.0, 90.0]), "bins.json")


def test_race_and_test_modes_need_authorization_and_race_has_no_test_path():
    class A:
        authorize_inference = False
        authorize_test_scoring = False

    with pytest.raises(pr.PpbStop):
        pr.run_race(A())
    A.authorize_inference = True
    with pytest.raises(pr.PpbStop):
        pr.run_test(A())
    source = inspect.getsource(pr.run_race)
    assert "structures_test" not in source and "test_structs" not in source
    race_part = inspect.getsource(pr.main).split("test = sub.add_parser")[0]
    assert "structures-test" not in race_part and "winners-config" not in race_part


def test_winners_config_needs_winner_arm_to_model_mapping_and_race_block(tmp_path):
    cfg = json.loads(CONFIG.read_text())
    good = {"race": {"summary_sha256": "x"}, "winner": "C",
            "arm_to_model": {"A": "ridge", "B": "lgbm ecfp4", "C": "lgbm embedding", "D": "head"}}

    def write(name, payload):
        path = tmp_path / name
        path.write_text(json.dumps(payload))
        return path

    path = write("good.json", good)
    assert pr.load_winners(path, td.sha256_file(path), cfg)["winner"] == "C"
    bad_cases = {
        "no_race": {k: v for k, v in good.items() if k != "race"},
        "no_map": {k: v for k, v in good.items() if k != "arm_to_model"},
        "bad_winner": dict(good, winner="A@7"),
        "short_map": dict(good, arm_to_model={"A": "x", "B": "y", "C": "z"}),
        "blank_model": dict(good, arm_to_model=dict(good["arm_to_model"], D=" ")),
    }
    for name, payload in bad_cases.items():
        p = write(name + ".json", payload)
        with pytest.raises(pr.PpbStop):
            pr.load_winners(p, td.sha256_file(p), cfg)
    with pytest.raises(pr.PpbStop):
        pr.load_winners(path, "0" * 64, cfg)


def test_test_scoring_reports_ensemble_fu_bins_and_excluded_subsets():
    structures, _ = make_structures(40)
    y = pr.y_of(structures)
    stack = np.stack([y + 0.1, y - 0.1, y + 0.3])
    out = pr.score_test(structures, stack.mean(axis=0), stack, [90.0, 99.0, 99.9])
    assert out["ensemble"]["mae"] == pytest.approx(0.1)           # offsets +0.1, -0.1, +0.3 average to +0.1
    assert out["ensemble_fu"]["median_fold_error"] == pytest.approx(10 ** 0.1)
    assert out["ensemble_excl_ceiling"]["n"] == len(structures) - 1
    assert [b["bin"] for b in out["by_measured_percent_bound"]] == pd.bin_labels([90.0, 99.0, 99.9])
    assert out["member_mae"]["n_defined"] == 3
