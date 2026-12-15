"""Tests for the D068 hERG pipeline modules (herg_data, herg_slices, herg_run pure parts).

No checkpoints, no chemprop, no real encoder. The encoder load path, the embedding step and the reference-prediction
gate are NOT covered here; they are the unchanged `sub_run` machinery, covered by the timing run on one real member.
RDKit is not needed: structure keys are injected through a fake info function. Nothing here reads a sealed partition.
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

import herg_data as hd  # noqa: E402
import herg_run as hr  # noqa: E402
import herg_slices as hs  # noqa: E402
import sub_data as sd  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d068_herg/herg_config_v1.json"
PIN = REPO / "cyp/data/herg_karim_dataverse_vpzuhm_2026-12-15"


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


def make_structures(n=300, slice_of=None):
    rows = []
    for i in range(n):
        scaffold = "BIG" if i % 5 == 0 else ("" if i % 7 == 0 else f"S{i % 40}")
        rows.append(row(i, scaffold=scaffold, label=int(i % 2 == 0)))
        if i % 25 == 0:
            rows.append(row(i, stereo="b", scaffold=scaffold, label=int(i % 2 == 0)))
    kept, _ = hd.build_table(rows, fake_info)
    return hd.build_structures(kept, slice_of=slice_of)


# ------------------------------------------------------------------------------ source and hygiene
def write_source(tmp_path, rows, parts):
    tab, pt = tmp_path / "s.tab", tmp_path / "p.csv"
    tab.write_text("Drug_ID\tDrug\tY\n" + "".join(f"{i}\t{smi}\t{y}\n" for i, (smi, y) in enumerate(rows)))
    pt.write_text("Drug_ID,partition,inchikey\n" + "".join(f"{i},{p},x\n" for i, p in enumerate(parts)))
    return tab, pt


def test_reader_splits_by_partition_and_checks_alignment_and_labels(tmp_path):
    tab, pt = write_source(tmp_path, [("C", 1), ("CC", 0), ("CCC", 1)], ["train", "train", "external_test_I"])
    out = hd.read_herg_rows(tab, pt)
    assert [len(out[p]) for p in hd.PARTITIONS] == [2, 1, 0, 0]
    assert out["external_test_I"][0]["label"] == 1
    tab, pt = write_source(tmp_path, [("C", 2)], ["train"])
    with pytest.raises(hd.HergDataError):
        hd.read_herg_rows(tab, pt)
    tab, pt = write_source(tmp_path, [("C", 1)], ["somewhere"])
    with pytest.raises(hd.HergDataError):
        hd.read_herg_rows(tab, pt)
    tab, pt = write_source(tmp_path, [("C", 1), ("CC", 0)], ["train"])
    with pytest.raises(hd.HergDataError):
        hd.read_herg_rows(tab, pt)
    tab, pt = write_source(tmp_path, [("C", 1)], ["train"])
    pt.write_text("Drug_ID,partition,inchikey\n7,train,x\n")
    with pytest.raises(hd.HergDataError):
        hd.read_herg_rows(tab, pt)


def test_unparseable_duplicates_and_conflicts_are_counted():
    rows = [row(1, label=1), row(1, label=1, name="dup"), row(2, label=1), row(2, label=0, name="conf"),
            row(3, label=0), {"name": "x", "SMILES": "bad", "label": 0, "source": "t"}]
    kept, drops = hd.build_table(rows, fake_info)
    assert sorted(r["ik14"] for r in kept) == [conn(1), conn(3)]
    assert drops[sd.DROP_UNPARSEABLE] == {"n": 1, "positives": 0}
    assert drops[sd.DROP_DUPLICATE] == {"n": 1, "positives": 1}
    assert drops[sd.DROP_CONFLICT] == {"n": 2, "positives": 1}


def test_stereoisomers_with_different_labels_stay_separate_structures_of_one_compound():
    rows = [row(1, stereo="a", label=1), row(1, stereo="b", label=0), row(2, scaffold="")]
    kept, _ = hd.build_table(rows, fake_info)
    structures, compounds = hd.build_structures(kept)
    assert len(structures) == 3 and len(compounds) == 2
    assert compounds[conn(2)]["group"] == f"acyclic:{conn(2)}"
    assert {s["labels"][hd.ENDPOINT] for s in structures if s["compound_id"] == conn(1)} == {0, 1}


def test_external_flags_mark_connectivity_blocks_shared_with_training_and_the_pool():
    kept, _ = hd.build_table([row(1), row(2), row(3)], fake_info)
    structures, _ = hd.build_structures(kept, pool_ik14={conn(2)}, train_ik14={conn(3)})
    flags = {s["compound_id"]: (s["in_pool"], s["in_train_block"]) for s in structures}
    assert flags == {conn(1): (0, 0), conn(2): (1, 0), conn(3): (0, 1)}


# ------------------------------------------------------------------------------------- the split
def test_holdout_keeps_groups_whole_large_groups_in_dev_reaches_the_target_and_uses_no_labels():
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
    rows = hd.fold_support(dev, folds, 5)
    assert len(rows) == 25 and hd.check_fold_support(rows) == []
    rows[0] = dict(rows[0], validation_pos=0)
    assert hd.check_fold_support(rows) == [rows[0]]
    rows[0] = dict(rows[0], validation_pos=rows[0]["validation"])
    assert hd.check_fold_support(rows) == [rows[0]]


def test_structure_tables_round_trip_with_slice_and_flags(tmp_path):
    kept, _ = hd.build_table([row(i, label=i % 2) for i in range(6)], fake_info)
    slice_of = {k["ik"]: ("both" if i % 2 else "binding") for i, k in enumerate(kept)}
    structures, _ = hd.build_structures(kept, pool_ik14={conn(1)}, train_ik14={conn(2)}, slice_of=slice_of)
    path = tmp_path / "s.csv"
    td.write_csv_exclusive(path, hd.STRUCTURE_COLUMNS, [hd.structure_record(s) for s in structures])
    back = hd.read_structures(path)
    assert [b["ik"] for b in back] == [s["ik"] for s in structures]
    for b, s in zip(back, structures):
        assert (b["labels"], b["slice"], b["in_pool"], b["in_train_block"]) == (s["labels"], s["slice"], s["in_pool"], s["in_train_block"])
    path2 = tmp_path / "s2.csv"
    td.write_csv_exclusive(path2, hd.STRUCTURE_COLUMNS, [dict(hd.structure_record(structures[0]), slice="elsewhere")])
    with pytest.raises(hd.HergDataError):
        hd.read_structures(path2)


# --------------------------------------------------------------------------------------- slices
def rules():
    return json.loads(CONFIG.read_text())["slices"]


def test_description_classes_follow_the_frozen_keyword_rules():
    r = rules()
    assert hd.classify_description("Inhibition of hERG currents expressed in HEK293 cells by patch clamp", r) == "electrophysiology"
    assert hd.classify_description("Displacement of [3H]dofetilide from hERG", r) == "binding"
    assert hd.classify_description("Inhibition of hERG by rubidium efflux assay", r) == "flux_fluorescence"
    assert hd.classify_description("Inhibition of human ERG", r) == "other_unspecified"
    assert hd.classify_description(None, r) == "other_unspecified"
    assert hd.classify_description("retail detail", r) == "other_unspecified"      # no substring hits on \btail\b


def test_slice_rule_has_four_buckets_and_both_allows_a_third_class():
    f = hd.slice_from_classes
    assert f({"electrophysiology"}) == "electrophysiology" and f({"binding"}) == "binding"
    assert f({"electrophysiology", "binding"}) == "both"
    assert f({"electrophysiology", "binding", "flux_fluorescence"}) == "both"
    assert f({"electrophysiology", "other_unspecified"}) == "unknown"
    assert f({"flux_fluorescence"}) == "unknown" and f({"other_unspecified"}) == "unknown"
    assert f(set()) == "unknown" and f(None) == "unknown"


def test_slice_builder_keeps_only_exact_nm_nonduplicate_values_and_unmatched_default_to_unknown():
    r = rules()
    act = lambda smi, desc, **kw: dict({"canonical_smiles": smi, "assay_description": desc, "standard_units": "nM",  # noqa: E731
                                        "standard_relation": "=", "standard_value": "100", "potential_duplicate": 0}, **kw)
    acts = [act("A", "patch clamp"), act("A", "dofetilide binding"), act("B", "patch clamp"),
            act("B", "patch clamp", standard_relation=">"), act("C", "binding", standard_units="ug.mL-1"),
            act("D", "patch clamp", potential_duplicate=1), act("E", "patch clamp", standard_value="x"),
            act("F", "binding", standard_value="0"), act("bad", "binding")]
    ik = lambda smi: None if smi == "bad" else f"IK-{smi}"  # noqa: E731
    rows, summary = hs.build_slice_rows(acts, r, ik)
    by = {x["ik"]: x for x in rows}
    assert set(by) == {"IK-A", "IK-B"}
    assert by["IK-A"]["slice"] == "both" and by["IK-A"]["classes"] == "binding|electrophysiology"
    assert by["IK-B"]["slice"] == "electrophysiology" and by["IK-B"]["n_exact"] == 1
    assert summary["activities_without_inchikey"] == 1 and summary["compounds"] == 2


def test_slice_support_counts_every_slice_even_when_empty():
    kept, _ = hd.build_table([row(i, label=i % 2) for i in range(4)], fake_info)
    structures, _ = hd.build_structures(kept, slice_of={kept[0]["ik"]: "both"})
    sup = hd.slice_support(structures)
    assert set(sup) == set(hd.SLICES) and sup["both"]["n"] == 1 and sup["binding"] == {"n": 0, "positives": 0}


# --------------------------------------------------------------------------- cutoff and precision
def test_adjusted_precision_matches_bayes_and_reduces_to_precision_at_the_dataset_prevalence():
    assert hd.adjusted_precision(0.5, 0.1, 0.5) == pytest.approx(0.25 / 0.30)
    assert hd.adjusted_precision(0.5, 0.1, 0.05) == pytest.approx(0.025 / (0.025 + 0.095))
    assert hd.adjusted_precision(0.0, 0.0, 0.1) is None and hd.adjusted_precision(None, 0.1, 0.1) is None
    scores = np.array([0.9, 0.8, 0.7, 0.6, 0.4, 0.3])
    y = np.array([1, 1, 0, 1, 0, 0])
    call = hd.call_at(scores, y, 0.6, priors=(0.5,))
    assert call["precision"] == pytest.approx(3 / 4)
    assert call["adjusted_precision"]["0.5"] == pytest.approx(call["precision"])    # prior equal to prevalence


def test_threshold_table_has_one_row_per_distinct_score_and_matches_call_at():
    rng = np.random.default_rng(0)
    s = np.round(rng.random(60), 1)
    y = rng.integers(0, 2, 60)
    table = hd.threshold_table(s, y, (0.2,))
    assert [r["threshold"] for r in table] == sorted(set(s.tolist()))
    for r in table:
        c = hd.call_at(s, y, r["threshold"], (0.2,))
        assert (r["n_flagged"], r["tp"], r["fp"]) == (c["n_flagged"], c["tp"], c["fp"])
        assert r["precision"] == pytest.approx(c["precision"]) and r["recall"] == pytest.approx(c["recall"])
        assert r["adjusted_precision_at_0.2"] == pytest.approx(c["adjusted_precision"]["0.2"])
    recalls = [r["recall"] for r in table]
    assert recalls == sorted(recalls, reverse=True)


def test_cutoff_maximizes_recall_under_floor_and_count_and_ties_go_to_the_lowest_cutoff():
    scores = [0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]
    labels = [1, 1, 1, 0, 1, 0, 1, 0, 0, 0]
    # precision / recall by cutoff: .95 1.0/.2, .9 1.0/.4, .8 1.0/.6, .7 .75/.6, .6 .8/.8, .5 .667/.8, .4 .714/1.0
    r = hd.choose_cutoff(scores, labels, 0.75, 3)
    assert r["status"] == "ok" and r["cutoff"] == pytest.approx(0.6)
    assert r["call"]["n_flagged"] == 5 and r["call"]["recall"] == pytest.approx(0.8)
    loose = hd.choose_cutoff(scores, labels, 0.7, 3)
    assert loose["cutoff"] == pytest.approx(0.4) and loose["call"]["recall"] == pytest.approx(1.0)
    tie = hd.choose_cutoff([0.9, 0.8, 0.7, 0.6, 0.5], [1, 0, 0, 0, 1], 0.45, 1)   # 0.9 and 0.8 both recall 0.5
    assert tie["cutoff"] == pytest.approx(0.8) and tie["call"]["recall"] == pytest.approx(0.5)


def test_cutoff_applies_the_flag_count_and_floor_and_never_relaxes():
    scores = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4]
    labels = [1, 1, 0, 0, 1, 0]
    assert hd.choose_cutoff(scores, labels, 0.9, 1)["cutoff"] == pytest.approx(0.8)      # precision 1.0 at 0.8, two flagged
    assert hd.choose_cutoff(scores, labels, 0.9, 3)["status"] == "research_only"         # count rules out the only candidates
    none = hd.choose_cutoff(scores, labels, 0.99, 6)
    assert none["status"] == "research_only" and none["cutoff"] is None and none["call"] is None
    with pytest.raises(hd.HergDataError):
        hd.choose_cutoff(scores, labels, 1.0, 1)
    with pytest.raises(hd.HergDataError):
        hd.choose_cutoff(scores, labels, 0.5, 0)
    with pytest.raises(hd.HergDataError):
        hd.choose_cutoff([0.1, 0.2], [1, 1], 0.5, 1)           # a class is missing


def test_out_of_fold_score_is_the_mean_over_exactly_the_expected_holdouts():
    rows = [{"arm": "C", "ik": "i1", "label": 1, "slice": "both", "p": 0.2}, {"arm": "C", "ik": "i1", "label": 1, "slice": "both", "p": 0.4},
            {"arm": "C", "ik": "i2", "label": 0, "slice": "unknown", "p": 0.1}, {"arm": "C", "ik": "i2", "label": 0, "slice": "unknown", "p": 0.3},
            {"arm": "B", "ik": "i1", "label": 1, "slice": "both", "p": 0.9}]
    oof = hd.oof_scores(rows, "C", 2)
    assert oof["i1"] == (pytest.approx(0.3), 1, "both") and oof["i2"][0] == pytest.approx(0.2)
    with pytest.raises(hd.HergDataError):
        hd.oof_scores(rows, "C", 3)
    with pytest.raises(hd.HergDataError):
        hd.oof_scores(rows, "A", 2)
    with pytest.raises(hd.HergDataError):
        hd.oof_scores(rows + [{"arm": "C", "ik": "i2", "label": 1, "slice": "unknown", "p": 0.5}], "C", 2)


# ---------------------------------------------------------------------------- race summary
def toy_cfg(n_members=2):
    cfg = json.loads(CONFIG.read_text())
    cfg["members"]["n_members"] = n_members
    return cfg


def metric(arm, cell, auprc, pos=5, n=20, sl=None):
    row = {"cell_index": cell, "arm": arm, "auprc": auprc, "auroc": 0.6, "auprc_excl_pool": auprc, "n_val": n, "n_val_pos": pos}
    for s in hd.SLICES:
        ns, ps, au = (sl or {}).get(s, (0, 0, None))
        row[f"n_val_{s}"], row[f"n_val_pos_{s}"], row[f"auprc_{s}"] = ns, ps, au
    return row


def toy_rows(cfg, means, sl=None):
    return [metric(lab, c, means.get(lab, 0.1), sl=sl) for lab in hr.arm_labels(cfg) for c in range(cfg["members"]["n_members"])]


def test_arm_a_takes_its_best_l2_and_an_exact_l2_tie_goes_to_the_larger():
    cfg = toy_cfg()
    base = {"A@0.1": 0.3, "A@1": 0.4, "A@10": 0.5, "A@100": 0.5, "A@1000": 0.2, "A@10000": 0.2}
    summary = hr.summarize(toy_rows(cfg, base), cfg)
    assert summary["A"]["l2"] == 100.0 and summary["A"]["label"] == "A@100" and summary["A"]["at_grid_edge"] is False


def test_winner_is_highest_mean_with_ties_to_the_simpler_arm_and_slices_never_decide():
    cfg = toy_cfg()
    sl = {"binding": (10, 8, 0.99), "unknown": (10, 3, 0.2)}
    tie = hr.summarize(toy_rows(cfg, {"A@100": 0.40, "B": 0.40, "C": 0.30, "D": 0.40}, sl), cfg)
    sel = hr.select_winner(tie, cfg)
    assert sel["winner"] == "A" and sel["selection_biased"] is True and sel["slices_used_for_selection"] is False
    assert tie["A"]["prevalence"] == pytest.approx(0.25) and tie["A"]["auprc_minus_prevalence"] == pytest.approx(0.15)
    assert tie["A"]["slices_report_only"]["binding"]["auprc"]["mean"] == pytest.approx(0.99)
    assert tie["A"]["slices_report_only"]["binding"]["prevalence"] == pytest.approx(0.8)
    assert tie["A"]["slices_report_only"]["both"]["auprc"]["n_defined"] == 0
    head = hr.summarize(toy_rows(cfg, {"A@100": 0.30, "B": 0.35, "C": 0.30, "D": 0.50}), cfg)
    assert hr.select_winner(head, cfg)["winner"] == "D"


def test_fine_tune_trigger_needs_every_frozen_encoder_arm_below_the_ecfp4_baseline():
    cfg = toy_cfg()
    low = hr.summarize(toy_rows(cfg, {"A@100": 0.3, "B": 0.5, "C": 0.4, "D": 0.45}), cfg)
    assert hr.fine_tune_trigger(low)["triggered"] is True
    ok = hr.summarize(toy_rows(cfg, {"A@100": 0.3, "B": 0.5, "C": 0.55, "D": 0.45}), cfg)
    assert hr.fine_tune_trigger(ok)["triggered"] is False


def test_summary_stops_on_undefined_overall_auprc_or_wrong_member_count_but_not_on_undefined_slices():
    cfg = toy_cfg()
    rows = toy_rows(cfg, {})
    rows[0] = dict(rows[0], auprc=None)
    with pytest.raises(hr.HergStop):
        hr.summarize(rows, cfg)
    with pytest.raises(hr.HergStop):
        hr.summarize(toy_rows(cfg, {})[:-1], cfg)
    assert hr.summarize(toy_rows(cfg, {}), cfg)["B"]["slices_report_only"]["both"]["auprc"]["n_undefined"] == 2


def test_metric_row_reports_each_slice_and_leaves_an_unseen_class_undefined():
    val = [{"labels": {hd.ENDPOINT: y}, "in_pool": 0, "slice": s}
           for y, s in [(1, "binding"), (0, "binding"), (1, "binding"), (0, "unknown"), (0, "unknown"), (1, "both")]]
    p = np.array([0.9, 0.2, 0.8, 0.3, 0.1, 0.7])
    m = {"cell_index": 0, "repetition": 1, "fold": 1, "seed": 5}
    r = hr.metric_row(m, "C", {"n_train": 10, "n_train_pos": 5, "detail": ""}, val, p)
    assert (r["n_val_binding"], r["n_val_pos_binding"], r["auprc_binding"]) == (3, 2, pytest.approx(1.0))
    assert r["auprc_unknown"] is None and r["n_val_both"] == 1 and r["auprc_both"] is None
    assert r["n_val_electrophysiology"] == 0 and r["auprc_electrophysiology"] is None
    assert set(hr.METRIC_COLUMNS) >= set(r)


# ------------------------------------------------------------------------------ config / guards
def test_config_hash_gate_and_contract_values():
    cfg = hr.load_config(CONFIG, td.sha256_file(CONFIG))
    assert cfg["selection"]["candidate_order"] == ["A", "B", "C", "D"]
    assert cfg["members"]["n_members"] == 75 and cfg["split"]["dev_folds"] == 5 and cfg["split"]["dev_repetitions"] == 5
    assert cfg["split"]["test_fraction"] == 0.2 and cfg["split"]["large_group_min"] == 8
    assert cfg["arms"]["A"]["class_weight"] == "balanced"
    assert cfg["arms"]["B"]["kind"] == "lgbm_morgan" and cfg["arms"]["C"]["kind"] == "lgbm_embedding"
    assert cfg["slices"]["names"] == ["electrophysiology", "binding", "both", "unknown"] and cfg["slices"]["report_only"] is True
    assert cfg["threshold"]["precision_floor"] is None and cfg["threshold"]["min_flagged"] is None
    assert cfg["threshold"]["holdouts_per_structure"] == hr.EXPECTED_HOLDOUTS
    assert cfg["report_only"]["adjusted_precision_priors"] == [0.2, 0.1, 0.05]
    assert cfg["sources"]["herg"]["partition_sizes"] == {"train": 12620, "external_test_I": 44, "external_test_II": 41, "external_test_III": 740}
    with pytest.raises(hr.HergStop):
        hr.load_config(CONFIG, "0" * 64)


def test_config_with_a_preset_floor_other_arm_order_or_unweighted_arm_a_is_refused(tmp_path):
    def refused(mutate):
        raw = json.loads(CONFIG.read_text())
        mutate(raw)
        p = tmp_path / "c.json"
        p.write_text(json.dumps(raw))
        with pytest.raises(hr.HergStop):
            hr.load_config(p, td.sha256_file(p))
        p.unlink()
    refused(lambda r: r["arms"]["A"].update(class_weight=None))
    refused(lambda r: r["selection"].update(candidate_order=["A", "C", "B", "D"]))
    refused(lambda r: r["threshold"].update(precision_floor=0.85))
    refused(lambda r: r["threshold"].update(min_flagged=100))
    refused(lambda r: r["slices"].update(names=["electrophysiology", "binding", "unknown"]))
    refused(lambda r: r["report_only"].update(adjusted_precision_priors=[0.2, 1.5]))


def test_arm_b_and_c_head_and_member_rule_match_the_race_and_substrate_and_pgp_settings():
    race = json.loads((REPO / "cyp/artifacts/d038_tdi/tdi_race_config_v1.json").read_text())["arms"]
    sub = json.loads((REPO / "cyp/artifacts/d055_substrate/substrate_config_v1.json").read_text())
    pgp = json.loads((REPO / "cyp/artifacts/d056_pgp/pgp_config_v1.json").read_text())
    cfg = json.loads(CONFIG.read_text())
    assert cfg["arms"]["B"]["params"] == race["arm3_lgbm_morgan"]["params"] == sub["arms"]["B"]["params"]
    assert cfg["arms"]["C"]["params"] == race["arm2_lgbm_embedding"]["params"] == sub["arms"]["C"]["params"]
    assert cfg["shared_head"] == pgp["shared_head"] and cfg["members"] == pgp["members"]
    assert cfg["members"]["rule"] == sub["members"]["rule"]
    assert {k: cfg["split"][k] for k in ("test_seed", "dev_fold_seed_base", "dev_folds", "dev_repetitions")} == \
           {k: pgp["split"][k] for k in ("test_seed", "dev_fold_seed_base", "dev_folds", "dev_repetitions")}


def test_pinned_inputs_in_the_config_match_the_files_and_counts_when_present():
    cfg = json.loads(CONFIG.read_text())
    if not PIN.is_dir():
        pytest.skip("pin folder is not present")
    src = cfg["sources"]["herg"]
    assert td.sha256_file(PIN / src["file"]) == src["sha256"]
    assert td.sha256_file(PIN / src["partition_file"]) == src["partition_sha256"]
    parts = hd.read_herg_rows(PIN / src["file"], PIN / src["partition_file"])
    assert {p: len(r) for p, r in parts.items()} == src["partition_sizes"]
    assert sum(r["label"] for rs in parts.values() for r in rs) == src["n_positive"]
    sums = REPO / "cyp/data/chembl37_herg_chembl240_ic50_2026-12-15/SHA256SUMS"
    if sums.is_file():
        assert td.sha256_file(sums) == cfg["chembl_for_slices"]["sha256sums_sha256"]


def test_race_and_test_modes_need_authorization_and_race_and_threshold_have_no_sealed_path():
    class A:  # a bare namespace is enough: the guard fires before anything else is read
        authorize_inference = False
        authorize_sealed_scoring = False

    with pytest.raises(hr.HergStop):
        hr.run_race(A())
    A.authorize_inference = True
    with pytest.raises(hr.HergStop):
        hr.run_test(A())
    for fn in (hr.run_race, hr.run_threshold, hr.load_dev):
        source = inspect.getsource(fn)
        assert "structures_holdout" not in source and "structures_external" not in source and "sealed_structs" not in source
    main_source = inspect.getsource(hr.main)
    race_and_threshold = main_source.split("test = sub.add_parser")[0]
    assert "structures-holdout" not in race_and_threshold and "winners-config" not in race_and_threshold
    assert "external-test" not in race_and_threshold


def test_threshold_mode_applies_the_rule_only_with_floor_count_and_decision_reference_together():
    class A:
        config, config_sha256 = CONFIG, td.sha256_file(CONFIG)
        arm_label = "C"
        precision_floor, min_flagged, decision_ref = 0.8, None, None

    with pytest.raises(hr.HergStop):
        hr.run_threshold(A())
    A.precision_floor, A.min_flagged = None, 100
    with pytest.raises(hr.HergStop):
        hr.run_threshold(A())
    A.min_flagged, A.arm_label = None, "Z"
    with pytest.raises(hr.HergStop):
        hr.run_threshold(A())


def test_winners_config_needs_winner_arm_to_model_mapping_cutoff_decision_reference_and_race_block(tmp_path):
    cfg = json.loads(CONFIG.read_text())
    good = {"race": {"summary_sha256": "x"}, "winner": "C",
            "arm_to_model": {"A": "logistic", "B": "lgbm ecfp4", "C": "lgbm embedding", "D": "head"},
            "threshold": {"value": 0.6, "status": "ok", "decision_ref": "D069"}}

    def write(name, payload):
        path = tmp_path / name
        path.write_text(json.dumps(payload))
        return path

    path = write("good.json", good)
    assert hr.load_winners(path, td.sha256_file(path), cfg)["winner"] == "C"
    bad_cases = {
        "no_race": {k: v for k, v in good.items() if k != "race"},
        "no_map": {k: v for k, v in good.items() if k != "arm_to_model"},
        "bad_winner": dict(good, winner="A@7"),
        "short_map": dict(good, arm_to_model={"A": "x", "B": "y", "C": "z"}),
        "blank_model": dict(good, arm_to_model=dict(good["arm_to_model"], D=" ")),
        "research_only": dict(good, threshold={"value": None, "status": "research_only", "decision_ref": "D069"}),
        "no_decision_ref": dict(good, threshold={"value": 0.6, "status": "ok"}),
        "no_threshold": {k: v for k, v in good.items() if k != "threshold"},
    }
    for name, payload in bad_cases.items():
        p = write(name + ".json", payload)
        with pytest.raises(hr.HergStop):
            hr.load_winners(p, td.sha256_file(p), cfg)
    with pytest.raises(hr.HergStop):
        hr.load_winners(path, "0" * 64, cfg)


def test_partition_report_gives_the_call_the_pool_and_train_block_diagnostics_and_slices():
    structs = [{"labels": {hd.ENDPOINT: y}, "in_pool": pool, "in_train_block": tb, "slice": s}
               for y, pool, tb, s in [(1, 0, 0, "binding"), (0, 0, 0, "unknown"), (1, 1, 1, "both"), (0, 0, 1, "unknown"), (1, 0, 0, "unknown")]]
    p = np.array([0.9, 0.2, 0.8, 0.6, 0.4])
    rep = hr.partition_report(structs, p, 0.5, (0.1,))
    assert rep["at_frozen_cutoff"]["n_flagged"] == 3 and rep["at_frozen_cutoff"]["tp"] == 2
    assert rep["excl_pool_overlap"]["n"] == 4 and rep["n_shared_with_train_block"] == 2
    assert rep["excl_train_block_overlap"]["n"] == 3
    assert rep["slices_report_only"]["both"]["auprc"] is None and rep["slices_report_only"]["electrophysiology"] is None
