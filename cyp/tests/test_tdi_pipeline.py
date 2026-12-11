"""Tests for the D038 TDI head modules (tdi_data, tdi_head, tdi_run pure parts).

No torch, no chemprop, no checkpoints. The encoder load path, the embedding step and the
reference-prediction gate are NOT covered here; they are covered by the timing run on one real member.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_head as th  # noqa: E402
import tdi_run as tr  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
TRAIN_TDI = REPO / "cyp/data/openadmet_tdi_train_release_2026-12-10/cyp-challenge-TRAIN_TDI.csv"
PXR_TEST = REPO / "pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TEST_BLINDED.csv"


def row(name, smiles, d6=("", "", ""), a4=("", "", "")):
    """d6/a4 = (is_TDI, tdi_pic50, direct_pic50)."""
    return {
        "Molecule_Name": name, "SMILES": smiles,
        "CYP2D6_is_TDI": d6[0], "CYP2D6_pIC50_TDI_condition": d6[1],
        "CYP2D6_pIC50_direct_inhibition": d6[2],
        "CYP3A4_is_TDI": a4[0], "CYP3A4_pIC50_TDI_condition": a4[1],
        "CYP3A4_pIC50_direct_inhibition": a4[2],
    }


# -------------------------------------------------------------------- label table rules
def test_paired_rows_are_labels_and_one_arm_rows_are_dropped_with_reasons():
    rows = [
        row("a", "C", a4=("True", "5.1", "4.0")),
        row("b", "CC", a4=("False", "4.0", "4.2")),
        row("c", "CCC", a4=("False", "", "4.2")),
        row("d", "CCCC", a4=("False", "4.0", "")),
        row("e", "CCCCC", a4=("False", "", "")),
        row("f", "CCCCCC", a4=("", "4.0", "4.0")),
        row("g", "CCCCCCC", a4=("maybe", "4.0", "4.0")),
    ]
    kept, drops = td.build_paired_table(rows, "CYP3A4")
    assert [(r["Molecule_Name"], r["label"]) for r in kept] == [("a", 1), ("b", 0)]
    reasons = {d["Molecule_Name"]: d["reason"] for d in drops}
    assert reasons == {
        "c": td.DROP_MISSING_TDI, "d": td.DROP_MISSING_DIRECT, "e": td.DROP_MISSING_BOTH,
        "f": td.DROP_NO_LABEL, "g": td.DROP_BAD_LABEL,
    }
    assert td.summarize_drops(drops)[td.DROP_NO_LABEL] == {"n": 1, "positives": 0}


def test_one_arm_positive_label_is_still_never_a_label():
    kept, drops = td.build_paired_table([row("x", "C", a4=("True", "", "3.0"))], "CYP3A4")
    assert kept == []
    assert td.summarize_drops(drops)[td.DROP_MISSING_TDI] == {"n": 1, "positives": 1}


def test_duplicate_names_and_unknown_isoform_stop():
    with pytest.raises(td.TdiDataError):
        td.build_paired_table([row("a", "C"), row("a", "CC")], "CYP3A4")
    with pytest.raises(td.TdiDataError):
        td.build_paired_table([row("a", "C")], "CYP1A2")


# ------------------------------------------------------------------------------- purge
def test_purge_flags_exact_and_inchikey_matches_and_summary_counts():
    records = [
        {"Molecule_Name": "a", "SMILES": "C", "label": 1},
        {"Molecule_Name": "b", "SMILES": "OC", "label": 0},
        {"Molecule_Name": "c", "SMILES": "CO", "label": 1},
        {"Molecule_Name": "d", "SMILES": "CCC", "label": 0},
    ]
    fake_key = {"OC": "KEY1", "CO": "KEY1", "C": "KEY0", "CCC": "KEY3"}.get
    purge_smiles = {"C", "OC"}
    keys, failed = td.purge_key_set(sorted(purge_smiles), fake_key)
    flagged = td.flag_purge(records, purge_smiles, keys, fake_key)
    assert [(r["Molecule_Name"], r["purge_match"]) for r in flagged] == [
        ("a", "exact"), ("b", "exact"), ("c", "inchikey"), ("d", ""),
    ]
    summary = td.purge_summary(flagged)
    assert summary["before"] == {"n": 4, "positives": 2}
    assert summary["purged_exact"] == {"n": 2, "positives": 1}
    assert summary["purged_inchikey_additional"] == {"n": 1, "positives": 1}
    assert summary["after"] == {"n": 1, "positives": 0}
    assert failed == 0


def test_purge_without_key_function_is_exact_only():
    flagged = td.flag_purge([{"Molecule_Name": "a", "SMILES": "CO", "label": 0}], {"OC"})
    assert flagged[0]["purged"] == 0


def test_training_eligible_removes_only_purged_rows():
    rows = [{"purged": 1, "label": 1}, {"purged": 0, "label": 0}]
    assert td.training_eligible(rows) == [rows[1]]


# --------------------------------------------------------------------------- routing
def test_route_records_uses_pinned_names_and_counts_unrouted():
    records = [{"Molecule_Name": n, "label": 0} for n in "abcde"]
    manifest = {"training_names": ["a", "b"], "validation_names": ["c"]}
    routed = td.route_records(records, manifest)
    assert [r["Molecule_Name"] for r in routed["train"]] == ["a", "b"]
    assert [r["Molecule_Name"] for r in routed["validation"]] == ["c"]
    assert routed["unrouted"] == 2
    with pytest.raises(td.TdiDataError):
        td.route_records(records, {"training_names": ["a"], "validation_names": ["a"]})


# --------------------------------------------------------------------------- metrics
def test_binary_metrics_values_and_undefined_cases():
    m = td.binary_metrics([0, 0, 1, 1], [0.1, 0.4, 0.35, 0.8])
    assert m["auroc"] == pytest.approx(0.75)
    assert m["auprc"] == pytest.approx(0.8333333333, rel=1e-6)
    assert m["n"] == 4 and m["n_pos"] == 2 and m["prevalence"] == 0.5
    assert td.binary_metrics([0, 0], [0.1, 0.2])["auprc"] is None
    assert td.binary_metrics([1, 1], [0.1, 0.2])["auroc"] is None
    assert td.binary_metrics([], [])["n"] == 0
    with pytest.raises(td.TdiDataError):
        td.binary_metrics([0, 1], [0.1, float("nan")])


def test_mean_sd_reports_undefined_members():
    out = td.mean_sd([0.5, None, 0.7])
    assert out["n_defined"] == 2 and out["n_undefined"] == 1
    assert out["mean"] == pytest.approx(0.6)
    assert td.mean_sd([None])["mean"] is None


# ------------------------------------------------------------------------------- head
def synthetic(n=200, d=6, seed=3):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, d))
    y = (x[:, 0] + 0.5 * x[:, 1] + 0.3 * rng.normal(size=n) > 0).astype(int)
    return x, y


def test_head_learns_signal_is_deterministic_and_converges():
    x, y = synthetic()
    h1 = th.fit_logistic(x, y, l2=1.0, max_iter=100, tol=1e-8)
    h2 = th.fit_logistic(x, y, l2=1.0, max_iter=100, tol=1e-8)
    assert h1["converged"] and h1["n_iter"] < 100
    assert np.array_equal(h1["w"], h2["w"]) and h1["b"] == h2["b"]
    p = th.predict_proba(h1, x)
    assert td.binary_metrics(y, p)["auroc"] > 0.9
    assert np.all((p > 0) & (p < 1))


def test_head_rejects_bad_inputs_and_shape_mismatch():
    x, y = synthetic()
    with pytest.raises(th.HeadError):
        th.fit_logistic(x, np.zeros(len(y)), 1.0, 10, 1e-8)
    with pytest.raises(th.HeadError):
        th.fit_logistic(x, y[:-1], 1.0, 10, 1e-8)
    with pytest.raises(th.HeadError):
        th.fit_logistic(np.where(x > 2, np.nan, x), y, 1.0, 10, 1e-8)
    with pytest.raises(th.HeadError):
        th.fit_logistic(x, y, 0.0, 10, 1e-8)
    head = th.fit_logistic(x, y, 1.0, 100, 1e-8)
    with pytest.raises(th.HeadError):
        th.predict_proba(head, x[:, :3])


def test_head_handles_constant_feature_column():
    x, y = synthetic()
    x[:, 2] = 7.0
    head = th.fit_logistic(x, y, 1.0, 100, 1e-8)
    assert np.isfinite(th.predict_proba(head, x)).all()


# ----------------------------------------------------- member fit (fake embeddings only)
CONFIG = {"head": {"l2": 1.0, "max_iter": 100, "tol": 1e-8}}


def fake_world():
    x, y = synthetic(n=120, d=5)
    smiles = [f"S{i}" for i in range(120)]
    emb = dict(zip(smiles, x))
    records = [
        {"Molecule_Name": f"n{i}", "SMILES": smiles[i], "label": int(y[i]),
         "purged": 1 if i % 10 == 0 else 0, "purge_match": "exact" if i % 10 == 0 else ""}
        for i in range(120)
    ]

    def lookup(s):
        return np.array([emb[v] for v in s]) if s else np.empty((0, 5))

    return records, lookup


def test_fit_member_heads_removes_purged_training_rows_only_and_scores_validation():
    records, lookup = fake_world()
    train, val = records[:90], records[90:]
    routed = {iso: {"train": train, "validation": val} for iso in tr.ISOFORMS}
    f = tr.fit_member_heads(CONFIG, routed, lookup)["CYP3A4"]
    assert f["n_train_purged_removed"] == sum(r["purged"] for r in train) == 9
    assert f["n_train"] == 81
    assert f["n_val"] == 30
    assert f["auroc"] > 0.8 and f["head_converged"]
    assert len(f["p_val"]) == 30


def test_member_rows_and_validation_rows_have_the_declared_columns():
    records, lookup = fake_world()
    routed = {iso: {"train": records[:90], "validation": records[90:]} for iso in tr.ISOFORMS}
    member = {"cell_index": 7, "repetition": 1, "fold": 2, "seed": 20261101}
    result = {"member": member, "fitted": tr.fit_member_heads(CONFIG, routed, lookup)}
    rows = tr.member_metric_rows(result)
    assert len(rows) == 2 and set(rows[0]) == set(tr.METRIC_COLUMNS)
    vrows = tr.val_prediction_rows(result)
    assert set(vrows[0]) == set(tr.VAL_COLUMNS) and len(vrows) == 60
    assert tr.dev_summary(rows)["CYP2D6"]["n_members"] == 1


def test_test_ensemble_needs_all_150_members_and_averages_probabilities():
    records = [{"Molecule_Name": f"t{i}", "SMILES": f"S{i}", "label": i % 2} for i in range(10)]
    tables = {iso: {"records": records} for iso in tr.ISOFORMS}
    rng = np.random.default_rng(0)
    results = [
        {"fitted": {iso: {"p_test": rng.uniform(size=10)} for iso in tr.ISOFORMS}}
        for _ in range(tr.N_MEMBERS)
    ]
    out = tr.test_ensemble(results, tables)
    expected = np.mean([r["fitted"]["CYP3A4"]["p_test"] for r in results], axis=0)
    assert np.allclose(out["CYP3A4"]["mean_p"], expected)
    assert out["CYP3A4"]["stack"].shape == (150, 10)
    with pytest.raises(tr.TdiStop):
        tr.test_ensemble(results[:149], tables)


def test_timing_record_extrapolates_per_member_seconds_against_requested_wall():
    fake = {"member": {"cell_index": 3}, "timing": {"member_seconds": 4.0}, "gate": {},
            "state_sha256": "x", "embedding_dim": 300, "n_embedded": 10}
    fits = tr.timing_record(fake, 1000.0, False)
    assert fits["extrapolated_total_seconds"] == 600.0 and fits["fits_requested_wall"] is True
    assert fits["extrapolated_fraction_of_requested_wall"] == pytest.approx(0.6)
    assert tr.timing_record(fake, 500.0, False)["fits_requested_wall"] is False
    assert "fits_requested_wall" not in tr.timing_record(fake, None, False)


# ------------------------------------------------------------------------ prep end to end
def make_manifests(root: Path, names):
    root.mkdir(parents=True)
    for rep, fold in tr.fold_identities():
        (root / f"rep_{rep:02d}_fold_{fold:02d}.json").write_text(json.dumps({
            "training_names": names[:6], "validation_names": names[6:8],
        }))


def test_run_prep_writes_report_tables_and_counts(tmp_path):
    names = [f"n{i}" for i in range(10)]
    rows = [
        row(n, f"S{i}", d6=("True" if i % 2 else "False", "5", "4"),
            a4=("False", "5", "4") if i < 8 else ("False", "", "4"))
        for i, n in enumerate(names)
    ]
    train = tmp_path / "train.csv"
    with open(train, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    pxr = tmp_path / "pxr.csv"
    pxr.write_text("Molecule Name,SMILES\nx,S1\ny,S4\n")
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"config_version": "t", "head": {"l2": 1.0}, "isoforms": list(td.ISOFORMS),
                                  "purge": {}, "metrics": {}}))
    make_manifests(tmp_path / "manifests", names)

    class A:
        pass

    a = A()
    a.config, a.config_sha256 = str(config), td.sha256_file(config)
    a.tdi_train, a.tdi_train_sha256 = str(train), td.sha256_file(train)
    a.pxr_test, a.pxr_test_sha256 = str(pxr), td.sha256_file(pxr)
    a.split_manifest_root = str(tmp_path / "manifests")
    a.out_dir = str(tmp_path / "out")
    report = tr.run_prep(a, key_fn=None)

    d6, a4 = report["isoforms"]["CYP2D6"], report["isoforms"]["CYP3A4"]
    assert d6["purge"]["before"] == {"n": 10, "positives": 5}
    assert d6["purge"]["purged_exact"]["n"] == 2 and d6["purge"]["after"]["n"] == 8
    assert a4["purge"]["before"]["n"] == 8
    assert a4["drops"][td.DROP_MISSING_TDI] == {"n": 2, "positives": 0}
    assert report["paired_outside_pinned_pool"] == {"CYP2D6": 2, "CYP3A4": 0}
    out = tmp_path / "out"
    for name in ("tdi_labels_CYP2D6.csv", "tdi_labels_CYP3A4.csv", "tdi_fold_sizes.csv",
                 "tdi_prep_report.json", "tdi_prep_report.md"):
        assert (out / name).is_file()
    assert len(td.read_csv_rows(out / "tdi_fold_sizes.csv")) == 50 * 2
    assert "noisy" in (out / "tdi_prep_report.md").read_text()
    with pytest.raises(FileExistsError):
        tr.run_prep(a, key_fn=None)


def test_hash_mismatch_stops(tmp_path):
    f = tmp_path / "x.csv"
    f.write_text("a\n")
    with pytest.raises(tr.TdiStop):
        tr.verify_hash("x", f, "0" * 64)


# ----------------------------------------- recorded D038 counts on the preserved real data
@pytest.mark.skipif(not (TRAIN_TDI.is_file() and PXR_TEST.is_file()), reason="preserved data absent")
def test_recorded_d038_counts_on_preserved_train_tdi_file_exact_smiles_only():
    rows = td.read_csv_rows(TRAIN_TDI)
    pxr = {r["SMILES"] for r in td.read_csv_rows(PXR_TEST)}
    tables = tr.build_tables(rows, pxr, key_fn=None)
    a4, d6 = tables["CYP3A4"], tables["CYP2D6"]
    assert td.count_labels(a4["records"]) == {"n": 2334, "positives": 764}
    assert td.count_labels(d6["records"]) == {"n": 1493, "positives": 324}
    assert a4["purge"]["purged_exact"] == {"n": 512, "positives": 156}
    assert a4["purge"]["after"] == {"n": 1822, "positives": 608}
    assert d6["purge"]["purged_exact"]["n"] == 0


# ------------------------------------------------------- D038 L2 tuning amendment (pure parts)
def test_resolve_l2_accepts_scalar_or_per_isoform_mapping_and_rejects_bad_values():
    assert tr.resolve_l2({"l2": 1.0}, "CYP3A4") == 1.0
    assert tr.resolve_l2({"l2": {"CYP2D6": 10, "CYP3A4": 100}}, "CYP2D6") == 10.0
    with pytest.raises(tr.TdiStop):
        tr.resolve_l2({"l2": {"CYP3A4": 1}}, "CYP3A4")
    with pytest.raises(tr.TdiStop):
        tr.resolve_l2({"l2": -1.0}, "CYP3A4")


def test_fit_member_heads_uses_the_per_isoform_l2():
    records, lookup = fake_world()
    routed = {iso: {"train": records[:90], "validation": records[90:]} for iso in tr.ISOFORMS}
    cfg = {"head": {"l2": {"CYP2D6": 0.1, "CYP3A4": 1000.0}, "max_iter": 100, "tol": 1e-8}}
    out = tr.fit_member_heads(cfg, routed, lookup)
    assert out["CYP2D6"]["auroc"] != out["CYP3A4"]["auroc"]


def write_tuning_config(path, **over):
    cfg = {
        "base_head_config_sha256": "b" * 64,
        "l2_grid": [0.1, 1.0, 10.0],
        "selection": {"metric": "AUPRC", "per_isoform": True, "tie_break": "larger_l2"},
    }
    cfg.update(over)
    path.write_text(json.dumps(cfg))
    return td.sha256_file(path)


def test_load_tuning_config_enforces_the_frozen_grid_and_rule(tmp_path):
    p = tmp_path / "t.json"
    sha = write_tuning_config(p)
    assert tr.load_tuning_config(p, sha, "b" * 64)["l2_grid"] == [0.1, 1.0, 10.0]
    with pytest.raises(tr.TdiStop):                    # wrong base head config
        tr.load_tuning_config(p, sha, "c" * 64)
    with pytest.raises(tr.TdiStop):                    # hash mismatch
        tr.load_tuning_config(p, "0" * 64, "b" * 64)
    for bad in ({"l2_grid": [0.1, 10.0]},              # approved 1.0 missing
                {"l2_grid": [10.0, 1.0]},              # not ascending
                {"l2_grid": [0.0, 1.0]},               # non-positive
                {"selection": {"metric": "AUROC", "per_isoform": True, "tie_break": "larger_l2"}},
                {"selection": {"metric": "AUPRC", "per_isoform": False, "tie_break": "larger_l2"}}):
        sha = write_tuning_config(p, **bad)
        with pytest.raises(tr.TdiStop):
            tr.load_tuning_config(p, sha, "b" * 64)


def tune_rows_for(means_by_iso, converged=True):
    """150 members x grid x isoform with AUPRC equal to the given mean per (iso, l2)."""
    rows = []
    for cell in range(tr.N_MEMBERS):
        for iso, by_l2 in means_by_iso.items():
            for l2, value in by_l2.items():
                rows.append({"cell_index": cell, "repetition": 1, "fold": 1, "seed": 1, "isoform": iso,
                             "l2": l2, "n_train": 10, "n_val": 5, "n_val_pos": 2, "auprc": value,
                             "auroc": 0.5, "head_converged": converged, "head_iterations": 3})
    return rows


def test_select_l2_picks_best_mean_auprc_per_isoform_and_flags_grid_edge():
    grid = [0.1, 1.0, 10.0]
    rows = tune_rows_for({"CYP2D6": {0.1: 0.30, 1.0: 0.35, 10.0: 0.33},
                          "CYP3A4": {0.1: 0.50, 1.0: 0.52, 10.0: 0.55}})
    sel = tr.select_l2(tr.summarize_tuning(rows, grid))
    assert sel["CYP2D6"]["l2"] == 1.0 and sel["CYP2D6"]["at_grid_edge"] is False
    assert sel["CYP3A4"]["l2"] == 10.0 and sel["CYP3A4"]["at_grid_edge"] is True


def test_select_l2_tie_goes_to_larger_l2_and_undefined_auprc_stops():
    grid = [0.1, 1.0, 10.0]
    rows = tune_rows_for({"CYP2D6": {0.1: 0.4, 1.0: 0.4, 10.0: 0.3},
                          "CYP3A4": {0.1: 0.4, 1.0: 0.4, 10.0: 0.4}})
    sel = tr.select_l2(tr.summarize_tuning(rows, grid))
    assert sel["CYP2D6"]["l2"] == 1.0
    assert sel["CYP3A4"]["l2"] == 10.0
    rows[0]["auprc"] = None
    with pytest.raises(tr.TdiStop):
        tr.select_l2(tr.summarize_tuning(rows, grid))


def test_check_reproduces_dev_passes_on_equal_metrics_and_fails_on_drift():
    tune = [{"cell_index": c, "isoform": i, "l2": 1.0, "auprc": 0.5, "auroc": 0.6}
            for c in range(3) for i in tr.ISOFORMS]
    tune += [{"cell_index": 0, "isoform": "CYP3A4", "l2": 10.0, "auprc": 0.9, "auroc": 0.9}]
    dev = [{"cell_index": str(c), "isoform": i, "auprc": "0.5", "auroc": "0.6"}
           for c in range(3) for i in tr.ISOFORMS]
    ok = tr.check_reproduces_dev(tune, dev)
    assert ok["reproduced"] and ok["n_compared"] == 6
    dev[0]["auprc"] = "0.51"
    assert not tr.check_reproduces_dev(tune, dev)["reproduced"]
    dev[0]["auprc"] = "0.5"
    with pytest.raises(tr.TdiStop):                                    # a member absent from the dev rows
        tr.check_reproduces_dev(tune, dev[:-1])


def test_test_scoring_needs_the_frozen_post_race_config(tmp_path):
    base = tmp_path / "cfg.json"

    class A:
        authorize_inference = True
        score_test = True
        authorize_test_scoring = True
        tdi_test = "t.csv"
        tdi_test_sha256 = "x"
        config = str(base)

    spec = {"kind": "logistic", "l2": 100.0, "class_weight": None}
    for raw in (
        {"head": {"l2": 1.0}},                                                        # v1
        {"head": {"l2": {"CYP2D6": 100.0, "CYP3A4": 100.0}}, "tuning": {}},          # v2 (pre-race)
        {"head": {"l2": 1.0}, "race": {}},                                            # no head_specs
        {"head": {"l2": 1.0}, "race": {}, "head_specs": {"CYP2D6": spec}},            # one isoform
    ):
        base.write_text(json.dumps(raw))
        with pytest.raises(tr.TdiStop, match="(?i)post-race"):
            tr.run_fit(A())
    tr.require_frozen_test_config(
        {"race": {}, "head_specs": {"CYP2D6": spec, "CYP3A4": spec}})          # accepted
    with pytest.raises(ta.ArmError):
        tr.require_frozen_test_config(
            {"race": {}, "head_specs": {"CYP2D6": spec, "CYP3A4": {"kind": "svm"}}})


def test_process_member_refuses_a_test_table_in_tune_mode():
    with pytest.raises(tr.TdiStop, match="never load the test file"):
        tr.process_member(None, None, {}, None, {}, {}, test_tables={"x": 1}, l2_grid=[1.0])


# ------------------------------------------------------- D038 three-arm head race (pure parts)
LGBM = {"objective": "binary", "n_estimators": 20, "learning_rate": 0.1, "num_leaves": 7, "max_depth": 3,
        "min_child_samples": 5, "subsample": 0.8, "subsample_freq": 1, "colsample_bytree": 0.5,
        "reg_lambda": 1.0, "deterministic": True, "force_row_wise": True}


def test_balanced_weights_equalize_class_mass_and_sum_to_n_and_change_the_fit():
    y = np.array([1, 0, 0, 0, 0, 0, 0, 1])
    w = th.balanced_weights(y)
    assert w.sum() == pytest.approx(len(y))
    assert w[y == 1].sum() == pytest.approx(w[y == 0].sum())
    with pytest.raises(th.HeadError):
        th.balanced_weights([0, 0])
    x, yy = synthetic(n=150)
    base = th.fit_logistic(x, yy, 10.0, 100, 1e-8)
    ones = th.fit_logistic(x, yy, 10.0, 100, 1e-8, sample_weight=np.ones(len(yy)))
    bal = th.fit_logistic(x, yy, 10.0, 100, 1e-8, sample_weight=th.balanced_weights(yy))
    assert np.array_equal(base["w"], ones["w"]) and base["b"] == ones["b"]
    assert not np.allclose(base["w"], bal["w"])
    with pytest.raises(th.HeadError):
        th.fit_logistic(x, yy, 10.0, 100, 1e-8, sample_weight=np.zeros(len(yy)))


def test_validate_spec_accepts_the_arms_and_rejects_early_stopping_and_unknowns():
    ta.validate_spec({"kind": "logistic", "l2": 100.0, "class_weight": "balanced"})
    ta.validate_spec({"kind": "lgbm_embedding", "params": LGBM})
    ta.validate_spec({"kind": "lgbm_morgan", "params": LGBM})
    for bad in ({"kind": "svm"},
                {"kind": "logistic", "l2": 0},
                {"kind": "logistic", "l2": 1.0, "class_weight": "inverse"},
                {"kind": "lgbm_embedding"},
                {"kind": "lgbm_embedding", "params": {**LGBM, "early_stopping_round": 10}},
                {"kind": "lgbm_embedding", "params": {**LGBM, "random_state": 1}},
                {"kind": "lgbm_embedding", "params": {**LGBM, "bogus": 1}}):
        with pytest.raises(ta.ArmError):
            ta.validate_spec(bad)
    assert ta.feature_kind({"kind": "lgbm_morgan"}) == "morgan"
    assert ta.feature_kind({"kind": "logistic"}) == "embedding"


def test_lgbm_head_is_deterministic_per_seed_needs_threads_and_scores_signal():
    pytest.importorskip("lightgbm")
    x, y = synthetic(n=200, d=8)
    spec = {"kind": "lgbm_embedding", "params": LGBM}
    with pytest.raises(ta.ArmError):
        ta.fit_head(spec, x, y, seed=1, n_jobs=None, logistic_defaults={})
    h1 = ta.fit_head(spec, x, y, seed=1, n_jobs=1, logistic_defaults={})
    h2 = ta.fit_head(spec, x, y, seed=1, n_jobs=1, logistic_defaults={})
    p1, p2 = h1["predict"](x), h2["predict"](x)
    assert np.array_equal(p1, p2) and td.binary_metrics(y, p1)["auroc"] > 0.9
    assert h1["converged"] is None and h1["iterations"] == 20
    with pytest.raises(ta.ArmError):
        h1["predict"](x[:, :3])


def test_fingerprint_lookup_gives_2048_bit_ecfp4_and_caches():
    look = ta.make_fingerprint_lookup()
    m = look(["CCO", "c1ccccc1", "CCO"])
    assert m.shape == (3, 2048) and set(np.unique(m)) <= {0.0, 1.0}
    assert np.array_equal(m[0], m[2]) and m[0].sum() > 0
    assert look([]).shape == (0, 2048)


def test_head_spec_for_defaults_to_the_logistic_config_and_honours_head_specs():
    cfg = {"head": {"l2": {"CYP2D6": 10.0, "CYP3A4": 100.0}, "max_iter": 100, "tol": 1e-8}}
    assert tr.head_spec_for(cfg, "CYP2D6") == {"kind": "logistic", "l2": 10.0, "class_weight": None}
    spec = {"kind": "lgbm_morgan", "params": LGBM}
    cfg2 = {**cfg, "head_specs": {"CYP2D6": spec, "CYP3A4": spec}}
    assert tr.head_spec_for(cfg2, "CYP3A4")["kind"] == "lgbm_morgan"
    with pytest.raises(tr.TdiStop):
        tr.head_spec_for({**cfg, "head_specs": {"CYP2D6": spec}}, "CYP2D6")


def test_fit_member_heads_runs_every_head_kind_and_routes_features():
    pytest.importorskip("lightgbm")
    records, lookup = fake_world()
    rng = np.random.default_rng(5)
    fp = {r["SMILES"]: rng.integers(0, 2, size=16).astype(float) for r in records}
    fp_lookup = lambda s: np.array([fp[v] for v in s]) if s else np.empty((0, 16))  # noqa: E731
    routed = {iso: {"train": records[:90], "validation": records[90:]} for iso in tr.ISOFORMS}
    base = {"head": {"l2": 1.0, "max_iter": 100, "tol": 1e-8}}
    for spec in ({"kind": "logistic", "l2": 100.0, "class_weight": "balanced"},
                 {"kind": "lgbm_embedding", "params": LGBM},
                 {"kind": "lgbm_morgan", "params": LGBM}):
        cfg = {**base, "head_specs": {iso: spec for iso in tr.ISOFORMS}}
        out = tr.fit_member_heads(cfg, routed, lookup, None, fp_lookup, 7, 1)["CYP3A4"]
        assert out["n_train"] == 81 and out["n_val"] == 30 and len(out["p_val"]) == 30
    with pytest.raises(tr.TdiStop):       # Morgan head without a fingerprint lookup
        tr.fit_member_heads({**base, "head_specs": {i: {"kind": "lgbm_morgan", "params": LGBM}
                                                    for i in tr.ISOFORMS}}, routed, lookup, None, None, 7, 1)


RACE_CFG = REPO / "cyp/artifacts/d038_tdi/tdi_race_config_v1.json"


@pytest.mark.skipif(not RACE_CFG.is_file(), reason="race config absent")
def test_frozen_race_config_loads_and_a_tampered_copy_is_rejected(tmp_path):
    cfg = tr.load_race_config(RACE_CFG, td.sha256_file(RACE_CFG))
    assert list(cfg["arms"]) == ["arm1_logistic_balanced", "arm2_lgbm_embedding", "arm3_lgbm_morgan"]
    assert cfg["arms"]["arm2_lgbm_embedding"]["params"] == cfg["arms"]["arm3_lgbm_morgan"]["params"]
    assert cfg["arms"]["arm2_lgbm_embedding"]["params"]["n_estimators"] == 300
    with pytest.raises(tr.TdiStop):
        tr.load_race_config(RACE_CFG, "0" * 64)
    raw = td.read_json(RACE_CFG)
    for mutate in (
        lambda c: c["selection"].update(metric="AUROC"),
        lambda c: c["selection"].update(tie_break="larger_l2"),
        lambda c: c.update(candidate_order=c["candidate_order"][::-1]),
        lambda c: c["arms"]["arm2_lgbm_embedding"]["params"].update(early_stopping_round=10),
    ):
        bad = json.loads(json.dumps(raw))
        mutate(bad)
        p = tmp_path / "bad.json"
        p.write_text(json.dumps(bad))
        with pytest.raises((tr.TdiStop, ta.ArmError)):
            tr.load_race_config(p, td.sha256_file(p))


def race_summary(means):
    """means: iso -> arm -> mean AUPRC, 150 identical members each."""
    rows = [{"cell_index": c, "isoform": iso, "arm": arm, "auprc": v, "auroc": 0.5}
            for c in range(tr.N_MEMBERS) for iso, by in means.items() for arm, v in by.items()]
    return rows, tr.summarize_race(rows, list(next(iter(means.values()))))


ORDER = [tr.INCUMBENT, "arm1_logistic_balanced", "arm2_lgbm_embedding", "arm3_lgbm_morgan"]


def test_select_race_winner_per_isoform_with_incumbent_and_earlier_candidate_ties():
    rows, summary = race_summary({
        "CYP2D6": dict(zip(ORDER, [0.34, 0.36, 0.30, 0.31])),
        "CYP3A4": dict(zip(ORDER, [0.56, 0.56, 0.55, 0.50])),
    })
    sel = tr.select_race_winner(summary, ORDER)
    assert sel["CYP2D6"]["winner"] == "arm1_logistic_balanced"
    assert sel["CYP3A4"]["winner"] == tr.INCUMBENT          # exact tie goes to the earlier candidate
    assert sel["CYP3A4"]["selection_biased"] is True
    assert sel["CYP2D6"]["all_candidate_means"][tr.INCUMBENT] == pytest.approx(0.34)
    rows[0]["auprc"] = None
    with pytest.raises(tr.TdiStop):
        tr.select_race_winner(tr.summarize_race(rows, ORDER), ORDER)


def test_incumbent_rows_and_paired_difference():
    tune = [{"cell_index": str(c), "isoform": iso, "l2": l2, "auprc": "0.4", "auroc": "0.6"}
            for c in range(tr.N_MEMBERS) for iso in tr.ISOFORMS for l2 in ("1.0", "100.0")]
    inc = tr.incumbent_rows(tune, 100.0)
    assert len(inc) == 300 and all(r["arm"] == tr.INCUMBENT for r in inc)
    with pytest.raises(tr.TdiStop):
        tr.incumbent_rows(tune[:-4], 100.0)
    arm_rows = [{"cell_index": c, "isoform": iso, "arm": "arm1_logistic_balanced",
                 "auprc": 0.5 if c % 2 else 0.3, "auroc": 0.5}
                for c in range(tr.N_MEMBERS) for iso in tr.ISOFORMS]
    paired = tr.paired_vs_incumbent(arm_rows + inc, ["arm1_logistic_balanced"])
    d = paired["CYP3A4"]["arm1_logistic_balanced"]
    assert d["members_better"] == 75 and d["mean"] == pytest.approx(0.0)


def test_race_modes_never_take_a_test_table():
    with pytest.raises(tr.TdiStop, match="never load the test file"):
        tr.process_member(None, None, {}, None, {}, {}, test_tables={"x": 1}, race_arms={"a": {}})
    with pytest.raises(tr.TdiStop, match="separate"):
        tr.process_member(None, None, {}, None, {}, {}, l2_grid=[1.0], race_arms={"a": {}})
