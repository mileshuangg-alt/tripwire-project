"""Tests for the D056 P-gp pipeline modules (pgp_data, pgp_head, pgp_run pure parts).

No checkpoints, no chemprop, no real encoder. The encoder load path, the embedding step and the
reference-prediction gate are NOT covered here; they are the unchanged `sub_run` machinery, covered by the
timing run on one real member. RDKit is not needed: structure keys are injected through a fake info function.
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

import pgp_data as pd  # noqa: E402
import pgp_head as ph  # noqa: E402
import pgp_run as pr  # noqa: E402
import sub_data as sd  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d056_pgp/pgp_config_v1.json"


def fake_info(smiles):
    """'<14-char connectivity>/<stereo>/<scaffold>' -> keys; 'bad' does not parse."""
    if smiles == "bad":
        return None
    conn, stereo, scaffold = smiles.split("/")
    return {"ik": f"{conn}-{stereo}", "ik14": conn, "scaffold": scaffold}


def conn(i):
    return f"C{i:013d}"


def row(i, stereo="a", scaffold="S0", label=1, name=None):
    return {"name": name or f"n{i}{stereo}", "SMILES": f"{conn(i)}/{stereo}/{scaffold}", "label": label, "source": "t"}


def make_structures(n=300):
    """n compounds over several scaffolds (one large group, some acyclic); alternating labels."""
    rows = []
    for i in range(n):
        scaffold = "BIG" if i % 5 == 0 else ("" if i % 7 == 0 else f"S{i % 40}")
        rows.append(row(i, scaffold=scaffold, label=int(i % 2 == 0)))
        if i % 25 == 0:
            rows.append(row(i, stereo="b", scaffold=scaffold, label=int(i % 2 == 0)))
    kept, _ = pd.build_table(rows, fake_info)
    return pd.build_structures(kept)


# ------------------------------------------------------------------------------ source and hygiene
def test_reader_rejects_a_label_that_is_not_0_or_1(tmp_path):
    path = tmp_path / "p.tab"
    path.write_text("Drug_ID\tDrug\tY\na\tC\t1\nb\tCC\t2\n")
    with pytest.raises(pd.PgpDataError):
        pd.read_pgp_rows(path)
    path.write_text("Drug_ID\tDrug\tY\na\tC\t1\nb\tCC\t0\n")
    assert [r["label"] for r in pd.read_pgp_rows(path)] == [1, 0]


def test_unparseable_duplicates_and_conflicts_are_counted():
    rows = [row(1, label=1), row(1, label=1, name="dup"), row(2, label=1), row(2, label=0, name="conf"),
            row(3, label=0), {"name": "x", "SMILES": "bad", "label": 0, "source": "t"}]
    kept, drops = pd.build_table(rows, fake_info)
    assert sorted(r["ik14"] for r in kept) == [conn(1), conn(3)]
    assert drops[sd.DROP_UNPARSEABLE] == {"n": 1, "positives": 0}
    assert drops[sd.DROP_DUPLICATE] == {"n": 1, "positives": 1}
    assert drops[sd.DROP_CONFLICT] == {"n": 2, "positives": 1}


def test_stereoisomers_are_separate_structures_of_one_compound_and_acyclic_is_singleton():
    kept, _ = pd.build_table([row(1, "a", "S1"), row(1, "b", "S1"), row(2, "a", ""), row(3, "a", "")], fake_info)
    structures, compounds = pd.build_structures(kept, pool_ik14={conn(1)})
    assert len(structures) == 4 and len(compounds) == 3
    assert len(compounds[conn(1)]["structures"]) == 2 and compounds[conn(1)]["in_pool"] == 1
    assert compounds[conn(2)]["group"] != compounds[conn(3)]["group"]
    assert all(st["labels"] == {pd.ENDPOINT: st["labels"][pd.ENDPOINT]} for st in structures)


def test_source_hash_in_config_matches_the_pinned_file_and_row_count_when_present():
    cfg = json.loads(CONFIG.read_text())
    folder = REPO / "cyp/data/tdc_pgp_broccatelli_2026-12-11"
    if not folder.is_dir():
        pytest.skip("source folder is not present")
    src = cfg["sources"]["pgp"]
    assert td.sha256_file(folder / src["file"]) == src["sha256"]
    rows = pd.read_pgp_rows(folder / src["file"])
    assert len(rows) == 1219 and sum(r["label"] for r in rows) == 651


# ------------------------------------------------------------------------------------- the split
def test_holdout_keeps_groups_whole_large_groups_in_dev_and_no_labels_are_used():
    _, compounds = make_structures()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    groups = sd.group_members(compounds)
    for members in groups.values():
        inside = [m in test for m in members]
        assert all(inside) or not any(inside)
    assert not any(m in test for m in groups["BIG"])
    assert len(test) >= 0.2 * len(compounds)
    for fn in (sd.assign_test, sd.assign_dev_folds, sd.inner_split):
        assert not set(inspect.signature(fn).parameters) & {"structures", "labels", "label"}


def test_dev_folds_cover_every_dev_compound_and_fold_support_stops_on_a_missing_class():
    structures, compounds = make_structures()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    dev_ids = set(compounds) - test
    folds = sd.assign_dev_folds(compounds, dev_ids, 5, 5, 100)
    assert set(folds) == {1, 2, 3, 4, 5} and all(set(a) == dev_ids for a in folds.values())
    dev = [s for s in structures if s["compound_id"] in dev_ids]
    rows = pd.fold_support(dev, folds, 5)
    assert len(rows) == 25 and pd.check_fold_support(rows) == []
    assert sum(r["validation"] for r in rows if r["repetition"] == 1) == len(dev)
    rows[0] = dict(rows[0], validation_pos=0)
    assert pd.check_fold_support(rows) == [rows[0]]
    rows[0] = dict(rows[0], validation_pos=rows[0]["validation"])
    assert pd.check_fold_support(rows) == [rows[0]]


def test_structure_tables_round_trip(tmp_path):
    structures, _ = make_structures(40)
    path = tmp_path / "s.csv"
    td.write_csv_exclusive(path, pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in structures])
    back = pd.read_structures(path)
    assert [b["ik"] for b in back] == [s["ik"] for s in structures]
    assert all(b["labels"] == s["labels"] for b, s in zip(back, structures))


# ----------------------------------------------------------------------------------- threshold
def test_threshold_is_the_lowest_score_whose_pooled_precision_meets_the_target():
    scores = [0.95, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]
    labels = [1, 1, 1, 1, 0, 1, 0, 0, 0, 0]
    out = pd.choose_threshold(scores, labels, target_precision=0.8, recall_floor=0.2)
    # score >= 0.6 flags 6 with 5 true: 0.833; score >= 0.5 flags 7 with 5 true: 0.714 < 0.8
    assert out["status"] == "ok" and out["threshold"] == 0.6
    assert out["precision"] == pytest.approx(5 / 6) and out["recall"] == pytest.approx(1.0)
    assert out["n_flagged"] == 6 and out["tp"] == 5


def test_threshold_escalates_when_recall_is_below_the_floor_or_the_target_is_unreachable():
    scores = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05]
    labels = [1, 0, 0, 0, 1, 1, 1, 1, 1, 1]
    low_recall = pd.choose_threshold(scores, labels, target_precision=0.99, recall_floor=0.5)
    assert low_recall["status"] == "escalate_recall_below_floor" and low_recall["threshold"] is None
    assert low_recall["recall"] == pytest.approx(1 / 7)
    unreachable = pd.choose_threshold([0.9, 0.8, 0.7, 0.6], [0, 1, 0, 1], target_precision=0.9, recall_floor=0.1)
    assert unreachable["status"] == "escalate_target_unreachable" and unreachable["threshold"] is None
    with pytest.raises(pd.PgpDataError):
        pd.choose_threshold([0.5, 0.6], [1, 1], 0.8, 0.2)


def test_call_at_flags_scores_at_or_above_the_threshold():
    out = pd.call_at([0.9, 0.6, 0.6, 0.1], [1, 1, 0, 0], 0.6)
    assert out["n_flagged"] == 3 and out["tp"] == 2
    assert out["precision"] == pytest.approx(2 / 3) and out["recall"] == pytest.approx(1.0)
    assert pd.call_at([0.1], [1], 0.6)["precision"] is None


def test_out_of_fold_score_is_the_mean_over_exactly_the_expected_holdouts():
    rows = [{"arm": "B", "ik": "x", "label": 1, "p": p} for p in (0.2, 0.4)]
    rows += [{"arm": "B", "ik": "y", "label": 0, "p": p} for p in (0.1, 0.3)]
    rows += [{"arm": "C", "ik": "x", "label": 1, "p": 0.9}]
    oof = pd.oof_scores(rows, "B", expected_members=2)
    assert oof["x"] == (pytest.approx(0.3), 1) and oof["y"] == (pytest.approx(0.2), 0)
    with pytest.raises(pd.PgpDataError):
        pd.oof_scores(rows, "B", expected_members=3)
    with pytest.raises(pd.PgpDataError):
        pd.oof_scores(rows, "Z", expected_members=2)
    assert pr.EXPECTED_HOLDOUTS == 15


# ------------------------------------------------------------------------------ head and arms
def head_cfg():
    cfg = dict(json.loads(CONFIG.read_text())["shared_head"], ffn_hidden_dim=16, max_epochs=30, patience=30,
               head_lr={"init": 5e-3, "peak": 5e-3, "final": 5e-3, "warmup_epochs": 0})
    return cfg


def test_single_output_head_learns_a_simple_signal_and_is_reproducible():
    pytest.importorskip("torch")
    rng = np.random.default_rng(0)
    x = rng.normal(size=(200, 8))
    y = (x[:, 0] > 0).astype(float)
    fit = lambda: ph.fit_pgp_head(x[:150], y[:150], x[150:], y[150:], head_cfg(), seed=1)  # noqa: E731
    a, b = fit(), fit()
    p = a["predict"](x[150:])
    assert p.shape == (50,) and np.isfinite(p).all() and ((p > 0) & (p < 1)).all()
    assert np.allclose(p, b["predict"](x[150:]))
    assert td.binary_metrics(y[150:].astype(int), p)["auroc"] > 0.8


def toy_members():
    rng = np.random.default_rng(3)
    structures, compounds = make_structures(240)
    emb = {s["SMILES"]: rng.normal(size=6) + 1.5 * s["labels"][pd.ENDPOINT] * np.eye(6)[0] for s in structures}
    return structures, compounds, emb


def test_fit_member_runs_every_arm_with_balanced_weights_on_arm_a():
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
    fp_lookup = lambda smiles: np.array([emb[s] for s in smiles])   # noqa: E731
    out = pr.fit_member(cfg, {"seed": 1}, train, {"val": val}, emb_lookup, fp_lookup, n_jobs=1, torch_threads=1,
                        compounds=compounds)
    assert set(out) == {"A@1", "B", "C", "D"}
    y = np.array([s["labels"][pd.ENDPOINT] for s in val])
    for lab, fit in out.items():
        p = fit["pred"]["val"]
        assert p.shape == (len(val),) and np.isfinite(p).all()
        assert td.binary_metrics(y, p)["auroc"] > 0.7, lab
    only = pr.fit_member(cfg, {"seed": 1}, train, {"val": val}, emb_lookup, fp_lookup, 1, 1, only="C", compounds=compounds)
    assert set(only) == {"C"}


# ---------------------------------------------------------------------------- race summary
def metric(arm, cell, auprc, pos=5, n=20):
    return {"cell_index": cell, "arm": arm, "auprc": auprc, "auroc": 0.6, "auprc_excl_pool": auprc,
            "n_val": n, "n_val_pos": pos}


def toy_cfg(n_members=2):
    cfg = json.loads(CONFIG.read_text())
    cfg["members"]["n_members"] = n_members
    return cfg


def toy_rows(cfg, means):
    return [metric(lab, c, means.get(lab, 0.1)) for lab in pr.arm_labels(cfg) for c in range(cfg["members"]["n_members"])]


def test_arm_a_takes_its_best_l2_and_an_exact_l2_tie_goes_to_the_larger():
    cfg = toy_cfg()
    base = {"A@0.1": 0.3, "A@1": 0.4, "A@10": 0.5, "A@100": 0.5, "A@1000": 0.2, "A@10000": 0.2}
    summary = pr.summarize(toy_rows(cfg, base), cfg)
    assert summary["A"]["l2"] == 100.0 and summary["A"]["label"] == "A@100" and summary["A"]["at_grid_edge"] is False


def test_winner_is_highest_mean_with_ties_to_the_simpler_arm_and_prevalence_is_reported():
    cfg = toy_cfg()
    tie = pr.summarize(toy_rows(cfg, {"A@100": 0.40, "B": 0.40, "C": 0.30, "D": 0.40}), cfg)
    sel = pr.select_winner(tie, cfg)
    assert sel["winner"] == "A" and sel["selection_biased"] is True
    assert tie["A"]["prevalence"] == pytest.approx(0.25)
    assert tie["A"]["auprc_minus_prevalence"] == pytest.approx(0.15)
    head = pr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.35, "C": 0.30, "D": 0.50}), cfg)
    assert pr.select_winner(head, cfg)["winner"] == "D"
    cd = pr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.40, "C": 0.40, "D": 0.20}), cfg)
    assert pr.select_winner(cd, cfg)["winner"] == "B"


def test_fine_tune_trigger_needs_every_frozen_encoder_arm_below_the_ecfp4_baseline():
    cfg = toy_cfg()
    lose = pr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.50, "C": 0.40, "D": 0.35}), cfg)
    assert pr.fine_tune_trigger(lose)["triggered"] is True
    one_wins = pr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.50, "C": 0.55, "D": 0.35}), cfg)
    assert pr.fine_tune_trigger(one_wins)["triggered"] is False
    tied = pr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.50, "C": 0.50, "D": 0.35}), cfg)
    assert pr.fine_tune_trigger(tied)["triggered"] is False


def test_summary_stops_on_undefined_auprc_or_wrong_member_count():
    cfg = toy_cfg()
    rows = toy_rows(cfg, {})
    bad = [dict(r, auprc=None) if (r["arm"], r["cell_index"]) == ("B", 0) else r for r in rows]
    with pytest.raises(pr.PgpStop):
        pr.summarize(bad, cfg)
    with pytest.raises(pr.PgpStop):
        pr.summarize(rows[:-1], cfg)


# ------------------------------------------------------------------------------ config / guards
def test_config_hash_gate_and_contract_values():
    cfg = pr.load_config(CONFIG, td.sha256_file(CONFIG))
    assert cfg["selection"]["candidate_order"] == ["A", "B", "C", "D"]
    assert cfg["members"]["n_members"] == 75 and cfg["split"]["dev_folds"] == 5 and cfg["split"]["dev_repetitions"] == 5
    assert cfg["arms"]["A"]["class_weight"] == "balanced"
    assert cfg["arms"]["B"]["kind"] == "lgbm_morgan" and cfg["arms"]["C"]["kind"] == "lgbm_embedding"
    assert cfg["threshold"]["target_precision"] == 0.85 and cfg["threshold"]["recall_floor"] == 0.20
    assert cfg["threshold"]["holdouts_per_structure"] == pr.EXPECTED_HOLDOUTS
    with pytest.raises(pr.PgpStop):
        pr.load_config(CONFIG, "0" * 64)


def test_config_without_balanced_weights_or_with_other_arm_order_is_refused(tmp_path):
    raw = json.loads(CONFIG.read_text())
    raw["arms"]["A"]["class_weight"] = None
    p1 = tmp_path / "a.json"
    p1.write_text(json.dumps(raw))
    with pytest.raises(pr.PgpStop):
        pr.load_config(p1, td.sha256_file(p1))
    raw = json.loads(CONFIG.read_text())
    raw["selection"]["candidate_order"] = ["A", "C", "B", "D"]
    p2 = tmp_path / "b.json"
    p2.write_text(json.dumps(raw))
    with pytest.raises(pr.PgpStop):
        pr.load_config(p2, td.sha256_file(p2))


def test_arm_b_and_c_match_the_tdi_race_and_the_d055_substrate_settings():
    race = json.loads((REPO / "cyp/artifacts/d038_tdi/tdi_race_config_v1.json").read_text())["arms"]
    sub = json.loads((REPO / "cyp/artifacts/d055_substrate/substrate_config_v1.json").read_text())
    cfg = json.loads(CONFIG.read_text())
    assert cfg["arms"]["B"]["params"] == race["arm3_lgbm_morgan"]["params"] == sub["arms"]["B"]["params"]
    assert cfg["arms"]["C"]["params"] == race["arm2_lgbm_embedding"]["params"] == sub["arms"]["C"]["params"]
    assert cfg["shared_head"]["head_lr"] == sub["shared_head"]["head_lr"]
    assert cfg["members"]["rule"] == sub["members"]["rule"]


def test_race_and_test_modes_need_authorization_and_race_and_threshold_have_no_test_path():
    class A:  # a bare namespace is enough: the guard fires before anything else is read
        authorize_inference = False
        authorize_test_scoring = False

    with pytest.raises(pr.PgpStop):
        pr.run_race(A())
    A.authorize_inference = True
    with pytest.raises(pr.PgpStop):
        pr.run_test(A())
    for fn in (pr.run_race, pr.run_threshold):
        source = inspect.getsource(fn)
        assert "structures_test" not in source and "test_structs" not in source
    main_source = inspect.getsource(pr.main)
    race_and_threshold = main_source.split('test = sub.add_parser')[0]
    assert "structures-test" not in race_and_threshold and "winners-config" not in race_and_threshold


def test_winners_config_needs_winner_arm_to_model_mapping_threshold_and_race_block(tmp_path):
    cfg = json.loads(CONFIG.read_text())
    good = {"race": {"summary_sha256": "x"}, "winner": "C",
            "arm_to_model": {"A": "logistic", "B": "lgbm ecfp4", "C": "lgbm embedding", "D": "head"},
            "threshold": {"value": 0.6, "status": "ok"}}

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
        "escalated_threshold": dict(good, threshold={"value": None, "status": "escalate_recall_below_floor"}),
        "no_threshold": {k: v for k, v in good.items() if k != "threshold"},
    }
    for name, payload in bad_cases.items():
        p = write(name + ".json", payload)
        with pytest.raises(pr.PgpStop):
            pr.load_winners(p, td.sha256_file(p), cfg)
    with pytest.raises(pr.PgpStop):
        pr.load_winners(path, "0" * 64, cfg)
