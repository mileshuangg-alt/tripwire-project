"""Tests for the D055 substrate pipeline modules (sub_data, sub_head, sub_run pure parts).

No checkpoints, no chemprop, no real encoder. The encoder load path, the embedding step and the
reference-prediction gate are NOT covered here; they are covered by the timing run on one real
member. RDKit is not needed: structure keys are injected through a fake info function.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import sub_data as sd  # noqa: E402
import sub_head as sh  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d055_substrate/substrate_config_v1.json"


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


# ------------------------------------------------------------------------ per-isoform table
def test_unparseable_duplicates_and_conflicts_are_counted():
    rows = [
        row(1, label=1), row(1, label=1, name="dup"),      # same structure, same label: collapse
        row(2, label=1), row(2, label=0, name="conf"),     # same structure, conflicting: drop both
        row(3, label=0),
        {"name": "x", "SMILES": "bad", "label": 0, "source": "t"},
    ]
    kept, drops = sd.build_isoform_table(rows, fake_info)
    assert sorted(r["ik14"] for r in kept) == [conn(1), conn(3)]
    assert drops[sd.DROP_UNPARSEABLE] == {"n": 1, "positives": 0}
    assert drops[sd.DROP_DUPLICATE] == {"n": 1, "positives": 1}
    assert drops[sd.DROP_CONFLICT] == {"n": 2, "positives": 1}


def test_stereoisomers_stay_separate_structures_but_share_a_compound():
    kept, _ = sd.build_isoform_table([row(1, "a", label=1), row(1, "b", label=0)], fake_info)
    assert len(kept) == 2
    structures, compounds = sd.build_union({iso: (kept if iso == "CYP3A4" else []) for iso in sd.ISOFORMS})
    assert len(structures) == 2 and len(compounds) == 1
    assert {s["compound_id"] for s in structures} == {conn(1)}


# ------------------------------------------------------------------------------ union / groups
def make_union(n_compounds=200, group_size=3, big_group=12):
    """Compounds i in groups of group_size; the first `big_group` compounds form one large group."""
    tables = {iso: [] for iso in sd.ISOFORMS}
    for i in range(n_compounds):
        scaffold = "BIG" if i < big_group else f"S{(i - big_group) // group_size}"
        for k, iso in enumerate(sd.ISOFORMS):
            if (i + k) % 3 == 0:
                continue
            kept, _ = sd.build_isoform_table([row(i, scaffold=scaffold, label=(i // 2 + k) % 2)], fake_info)
            tables[iso].extend(kept)
    return sd.build_union(tables, pool_ik14={conn(5)})


def test_union_labels_come_from_each_isoforms_own_table():
    structures, compounds = make_union()
    s0 = next(s for s in structures if s["compound_id"] == conn(0))
    assert set(s0["labels"]) == {iso for k, iso in enumerate(sd.ISOFORMS) if (0 + k) % 3 != 0}
    assert compounds[conn(5)]["in_pool"] == 1 and compounds[conn(6)]["in_pool"] == 0


def test_acyclic_structures_are_singleton_groups():
    tables = {iso: [] for iso in sd.ISOFORMS}
    for i in range(3):
        kept, _ = sd.build_isoform_table([row(i, scaffold="")], fake_info)
        tables["CYP3A4"].extend(kept)
    _, compounds = sd.build_union(tables)
    assert len({c["group"] for c in compounds.values()}) == 3


# ------------------------------------------------------------------------------ test holdout
def test_holdout_keeps_groups_whole_and_large_groups_in_dev():
    _, compounds = make_union()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    groups = sd.group_members(compounds)
    for g, members in groups.items():
        inside = [m in test for m in members]
        assert all(inside) or not any(inside)
    assert not any(m in test for m in groups["BIG"])
    assert len(test) >= 0.2 * len(compounds)
    assert test == sd.assign_test(compounds, 0.2, 8, seed=7)
    assert test != sd.assign_test(compounds, 0.2, 8, seed=8)


def test_split_functions_take_no_labels():
    import inspect

    _, compounds = make_union()
    assert "labels" not in next(iter(compounds.values()))
    for fn in (sd.assign_test, sd.assign_dev_folds, sd.inner_split):
        names = set(inspect.signature(fn).parameters)
        assert not names & {"structures", "labels", "label"}


# ---------------------------------------------------------------------------------- dev folds
def test_dev_folds_cover_every_dev_compound_once_per_repetition_and_keep_groups_whole():
    _, compounds = make_union()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    dev = set(compounds) - test
    folds = sd.assign_dev_folds(compounds, dev, k=5, repetitions=5, seed_base=100)
    assert set(folds) == {1, 2, 3, 4, 5}
    groups = sd.group_members(compounds, dev)
    for rep, assignment in folds.items():
        assert set(assignment) == dev and set(assignment.values()) <= {1, 2, 3, 4, 5}
        assert not (set(assignment) & test)
        for members in groups.values():
            assert len({assignment[m] for m in members}) == 1
    assert folds[1] != folds[2]
    assert folds == sd.assign_dev_folds(compounds, dev, 5, 5, 100)


def test_fold_support_and_class_check():
    structures, compounds = make_union()
    test = sd.assign_test(compounds, 0.2, 8, seed=7)
    dev_ids = set(compounds) - test
    folds = sd.assign_dev_folds(compounds, dev_ids, 5, 5, 100)
    dev = [s for s in structures if s["compound_id"] in dev_ids]
    rows = sd.fold_support(dev, folds, 5)
    assert len(rows) == 5 * 5 * 4
    assert sd.check_fold_support(rows) == []
    rows[0] = dict(rows[0], validation_pos=0)
    assert sd.check_fold_support(rows) == [rows[0]]


def test_inner_split_takes_whole_groups_of_the_training_compounds_only():
    _, compounds = make_union()
    train = set(list(compounds)[:120])
    inner = sd.inner_split(compounds, train, 0.1765, seed=3)
    assert inner <= train and len(inner) >= 0.1765 * len(train)
    for members in sd.group_members(compounds, train).values():
        assert len({m in inner for m in members}) == 1


# ------------------------------------------------------------------------------ table round trip
def test_structure_tables_round_trip(tmp_path):
    structures, _ = make_union(30)
    path = tmp_path / "s.csv"
    td.write_csv_exclusive(path, sd.STRUCTURE_COLUMNS, [sd.structure_record(s) for s in structures])
    back = sd.read_structures(path)
    assert [b["ik"] for b in back] == [s["ik"] for s in structures]
    assert all(b["labels"] == s["labels"] for b, s in zip(back, structures))


# ------------------------------------------------------------------------------ head pieces
def test_noam_shape_and_endpoints():
    init, peak, final = 1e-5, 1e-3, 1e-4
    assert sh.noam_lr(0, 1000, 100, init, peak, final) == pytest.approx(init)
    assert sh.noam_lr(100, 1000, 100, init, peak, final) == pytest.approx(peak)
    assert sh.noam_lr(1000, 1000, 100, init, peak, final) == pytest.approx(final)
    assert sh.noam_lr(50, 1000, 100, init, peak, final) == pytest.approx((init + peak) / 2)


def test_shared_head_validates_its_config():
    cfg = json.loads(CONFIG.read_text())["shared_head"]
    sh.validate_cfg(cfg)
    with pytest.raises(sh.SharedHeadError):
        sh.validate_cfg(dict(cfg, ffn_num_layers=2))
    with pytest.raises(sh.SharedHeadError):
        sh.validate_cfg({k: v for k, v in cfg.items() if k != "patience"})


def test_masked_bce_ignores_missing_labels():
    torch = pytest.importorskip("torch")
    logits = torch.tensor([[0.0, 100.0, 0.0, 0.0]])
    y = torch.tensor([[1.0, 0.0, 0.0, 0.0]])
    full = sh.masked_bce(logits, y, torch.tensor([[1.0, 1.0, 1.0, 1.0]]))
    masked = sh.masked_bce(logits, y, torch.tensor([[1.0, 0.0, 1.0, 1.0]]))
    assert float(masked) == pytest.approx(np.log(2.0), rel=1e-5)
    assert float(full) > float(masked)


def test_shared_head_learns_a_simple_signal_and_is_reproducible():
    pytest.importorskip("torch")
    rng = np.random.default_rng(0)
    x = rng.normal(size=(200, 8))
    y = np.full((200, 4), np.nan)
    y[:, 0] = (x[:, 0] > 0).astype(float)
    y[::2, 1] = (x[::2, 1] > 0).astype(float)          # isoform 2 observed on half the rows
    # The real schedule warms up for 10 epochs, so a short synthetic run would never leave the warmup.
    # A constant learning rate tests that the head can learn at all; the schedule shape has its own test.
    cfg = dict(json.loads(CONFIG.read_text())["shared_head"], ffn_hidden_dim=16, max_epochs=30, patience=30,
               head_lr={"init": 5e-3, "peak": 5e-3, "final": 5e-3, "warmup_epochs": 0})
    fit = lambda: sh.fit_shared_head(x[:150], y[:150], x[150:], y[150:], cfg, seed=1)  # noqa: E731
    a, b = fit(), fit()
    p = a["predict"](x[150:])
    assert p.shape == (50, 4) and np.isfinite(p).all() and ((p > 0) & (p < 1)).all()
    assert np.allclose(p, b["predict"](x[150:]))
    assert td.binary_metrics(y[150:, 0].astype(int), p[:, 0])["auroc"] > 0.8


# ---------------------------------------------------------------------------- race summary
def metric(iso, arm, cell, auprc, pos=5, n=20):
    return {"cell_index": cell, "isoform": iso, "arm": arm, "auprc": auprc, "auroc": 0.6,
            "auprc_excl_pool": auprc, "n_val": n, "n_val_pos": pos}


def toy_cfg(n_members=2):
    cfg = json.loads(CONFIG.read_text())
    cfg["members"]["n_members"] = n_members
    return cfg


def toy_rows(cfg, means):
    """means: iso -> arm label -> mean auprc (same value for every member)."""
    return [metric(iso, lab, c, means[iso].get(lab, 0.1)) for iso in sd.ISOFORMS
            for lab in sr.arm_labels(cfg) for c in range(cfg["members"]["n_members"])]


def test_arm_a_takes_its_best_l2_and_an_exact_l2_tie_goes_to_the_larger():
    cfg = toy_cfg()
    base = {"A@0.1": 0.3, "A@1": 0.4, "A@10": 0.5, "A@100": 0.5, "A@1000": 0.2, "A@10000": 0.2}
    summary = sr.summarize(toy_rows(cfg, {iso: base for iso in sd.ISOFORMS}), cfg)
    assert summary["CYP3A4"]["A"]["l2"] == 100.0 and summary["CYP3A4"]["A"]["label"] == "A@100"
    assert summary["CYP3A4"]["A"]["at_grid_edge"] is False


def test_winner_is_highest_mean_and_an_exact_tie_goes_to_the_simpler_arm():
    cfg = toy_cfg()
    means = {iso: {"A@100": 0.40, "B": 0.40, "C": 0.30, "D": 0.40} for iso in sd.ISOFORMS}
    means["CYP2D6"] = {"A@100": 0.30, "B": 0.35, "C": 0.30, "D": 0.50}
    selection = sr.select_winners(sr.summarize(toy_rows(cfg, means), cfg), cfg)
    assert selection["CYP1A2"]["winner"] == "A"          # A, B, D tie: simplest (A) wins
    assert selection["CYP2D6"]["winner"] == "D"
    assert selection["CYP2D6"]["selection_biased"] is True


def test_summary_stops_on_undefined_auprc_or_wrong_member_count():
    cfg = toy_cfg()
    rows = toy_rows(cfg, {iso: {} for iso in sd.ISOFORMS})
    bad = [dict(r, auprc=None) if (r["isoform"], r["arm"], r["cell_index"]) == ("CYP1A2", "B", 0) else r for r in rows]
    with pytest.raises(sr.SubStop):
        sr.summarize(bad, cfg)
    with pytest.raises(sr.SubStop):
        sr.summarize(rows[:-1], cfg)


# ------------------------------------------------------------------------------ config / guards
def test_config_hash_gate_and_contract_values(tmp_path):
    sha = td.sha256_file(CONFIG)
    cfg = sr.load_config(CONFIG, sha)
    assert cfg["selection"]["candidate_order"] == ["A", "B", "C", "D"]
    assert cfg["members"]["n_members"] == 75 and cfg["split"]["dev_folds"] == 5
    with pytest.raises(sr.SubStop):
        sr.load_config(CONFIG, "0" * 64)


def test_arm_b_and_c_match_the_tdi_race_settings():
    race = json.loads((REPO / "cyp/artifacts/d038_tdi/tdi_race_config_v1.json").read_text())["arms"]
    cfg = json.loads(CONFIG.read_text())["arms"]
    assert cfg["B"]["params"] == race["arm3_lgbm_morgan"]["params"]
    assert cfg["C"]["params"] == race["arm2_lgbm_embedding"]["params"]


def test_source_hashes_in_config_match_files_on_disk_when_present():
    cfg = json.loads(CONFIG.read_text())
    tdc_dir = REPO / "cyp/data/tdc_cyp_substrate_carbonmangels_2026-12-11"
    ni_dir = REPO / "cyp/data/ni2025_cyp1a2_substrate_figshare26630515_v4_2026-12-11"
    if not tdc_dir.is_dir() or not ni_dir.is_dir():
        pytest.skip("source folders are not present")
    for iso in ("CYP2C9", "CYP2D6", "CYP3A4"):
        s = cfg["sources"][iso]
        assert td.sha256_file(tdc_dir / s["file"]) == s["sha256"]
    for item in cfg["sources"]["CYP1A2"]["files"]:
        assert td.sha256_file(ni_dir / item["file"]) == item["sha256"]


def test_race_and_test_modes_need_authorization_and_race_has_no_test_path():
    class A:  # a bare namespace is enough: the guard fires before anything else is read
        authorize_inference = False
        authorize_test_scoring = False

    with pytest.raises(sr.SubStop):
        sr.run_race(A())
    A.authorize_inference = True
    with pytest.raises(sr.SubStop):
        sr.run_test(A())
    import argparse
    import inspect

    source = inspect.getsource(sr.run_race)
    assert "structures_test" not in source and "test_structs" not in source
    parser_source = inspect.getsource(sr.main)
    race_block = parser_source.split('test = sub.add_parser')[0]
    assert "structures-test" not in race_block and argparse


def test_winner_config_must_name_every_isoform_a_valid_arm_and_a_race_block(tmp_path):
    cfg = json.loads(CONFIG.read_text())
    path = tmp_path / "w.json"
    good = {"race": {"summary_sha256": "x"}, "winners": {iso: "A@100" for iso in sd.ISOFORMS}}
    path.write_text(json.dumps(good))
    assert sr.load_winners(path, td.sha256_file(path), cfg)["winners"]["CYP1A2"] == "A@100"
    for bad in ({"winners": good["winners"]}, {"race": {}, "winners": {"CYP1A2": "A@100"}},
                {"race": {}, "winners": dict(good["winners"], CYP1A2="A@7")}):
        path2 = tmp_path / f"w{len(str(bad))}.json"
        path2.write_text(json.dumps(bad))
        with pytest.raises(sr.SubStop):
            sr.load_winners(path2, td.sha256_file(path2), cfg)
