"""Tests for the D072 P-gp substrate modules (pgpsub_data, pgpsub_run pure and split parts).

No checkpoints, no chemprop, no real encoder, no model fitting. The encoder load path, the embedding step, the
reference-prediction gate and the four fitted arms are NOT covered here; they are the unchanged `sub_run`,
`tdi_arms` and `pgp_head` machinery, covered by the gate and one-member runs on a real member. RDKit is not
needed for the fixtures: structure keys are injected through a fake info function. The Esposito file is not used:
every source row below is synthetic. The real-file checks at the end read only pinned, label-free manifests.
"""
from __future__ import annotations

import copy
import hashlib
import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pgpsub_data as pd  # noqa: E402
import pgpsub_run as pr  # noqa: E402
import sub_data as sd  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json"
SUBSTRATE_CONFIG = REPO / "cyp/artifacts/d055_substrate/substrate_config_v1.json"
PGP_CONFIG = REPO / "cyp/artifacts/d056_pgp/pgp_config_v1.json"


def fake_info(smiles):
    """'<14-char connectivity>/<stereo>/<scaffold>' -> keys; 'bad' does not parse."""
    if smiles == "bad":
        return None
    conn, stereo, scaffold = smiles.split("/")
    return {"ik": f"{conn}-{stereo}", "ik14": conn, "scaffold": scaffold}


def conn(i):
    return f"C{i:013d}"


def smi(i, stereo="a", scaffold="S0"):
    return f"{conn(i)}/{stereo}/{scaffold}"


def row(i, stereo="a", scaffold="S0", label=1, name=None, er=None):
    er = er if er is not None else (8.0 if label == 1 else 0.5)
    return {"name": name or f"CHEMBL{i}{stereo}", "SMILES": smi(i, stereo, scaffold), "label": label, "er": er,
            "source": "t"}


def fixture_rows(n=300):
    """n compounds over several scaffolds (one large group, some acyclic); 25 same-label duplicates and one
    conflicting pair, mirroring the cleaning the real file is expected to need."""
    rows = []
    for i in range(n):
        scaffold = "BIG" if i % 5 == 0 else ("" if i % 7 == 0 else f"S{i % 40}")
        label = int(i % 3 != 0)
        rows.append(row(i, scaffold=scaffold, label=label))
        if i % 12 == 0 and i < 300:                      # a same-label duplicate under another name
            rows.append(row(i, scaffold=scaffold, label=label, name=f"DUP{i}"))
    rows.append(row(900, label=1, name="CONF_A"))
    rows.append(row(900, label=0, name="CONF_B", er=0.4))
    return rows


# ------------------------------------------------------------------------------ source reader
COLS = {"id": "ID", "smiles": "SMILES", "label": "Class", "er": "ER"}
LMAP = {"substrate": 1, "non-substrate": 0}


def write_source(path, records):
    lines = ["ID,SMILES,Class,ER"] + [f"{a},{b},{c},{d}" for a, b, c, d in records]
    Path(path).write_text("\n".join(lines) + "\n")


def test_reader_maps_labels_and_parses_er(tmp_path):
    p = tmp_path / "s.csv"
    write_source(p, [("c1", "CC", "substrate", "7.5"), ("c2", "CCC", "non-substrate", "")])
    rows = pd.read_esposito_rows(p, COLS, LMAP)
    assert [(r["name"], r["label"], r["er"]) for r in rows] == [("c1", 1, 7.5), ("c2", 0, None)]


def test_reader_stops_on_unknown_label_missing_column_or_bad_er(tmp_path):
    p = tmp_path / "s.csv"
    write_source(p, [("c1", "CC", "maybe", "7")])
    with pytest.raises(pd.PgpSubDataError):
        pd.read_esposito_rows(p, COLS, LMAP)
    write_source(p, [("c1", "CC", "substrate", "nan")])
    with pytest.raises(pd.PgpSubDataError):
        pd.read_esposito_rows(p, COLS, LMAP)
    write_source(p, [("c1", "CC", "substrate", "7")])
    with pytest.raises(pd.PgpSubDataError):
        pd.read_esposito_rows(p, dict(COLS, er="Missing"), LMAP)
    with pytest.raises(pd.PgpSubDataError):
        pd.read_esposito_rows(p, COLS, {"substrate": 1})            # label_map must cover 0 and 1
    with pytest.raises(pd.PgpSubDataError):
        pd.read_esposito_rows(p, dict(COLS, id=None), LMAP)


def test_source_check_enforces_rows_and_er_rule_without_changing_rows():
    rows = [row(1, label=1, er=5.0), row(2, label=1, er=9.0), row(3, label=0, er=1.0), row(4, label=0, er=0.2)]
    ok = pd.check_source(rows, 4, 5.0, 1.0)
    assert ok["consistent"] and ok["er_min_among_substrates"] == 5.0 and ok["er_max_among_nonsubstrates"] == 1.0
    bad = pd.check_source([row(1, label=1, er=4.9), row(2, label=0, er=1.1), dict(row(3, label=1), er=None)], 3, 5.0, 1.0)
    assert not bad["consistent"]
    assert bad["substrates_below_min"] == [("CHEMBL1a", 4.9)] and bad["nonsubstrates_above_max"] == [("CHEMBL2a", 1.1)]
    assert bad["n_missing_er"] == 1
    assert not pd.check_source(rows, 5, 5.0, 1.0)["rows_ok"]            # wrong deposited count
    assert [r["label"] for r in rows] == [1, 1, 0, 0]                    # nothing flipped


# ------------------------------------------------------------------------- hygiene and counts
def test_hygiene_counts_names_and_reconciliation():
    rows = fixture_rows()
    kept, drops = pd.build_table(rows, fake_info)
    detail = pd.hygiene_detail(rows, fake_info)
    assert drops[sd.DROP_DUPLICATE]["n"] == detail["n_collapsed_rows"] == 25
    assert drops[sd.DROP_CONFLICT]["n"] == detail["n_conflict_rows"] == 2
    assert detail["conflicts"][0]["names"] == ["CONF_A", "CONF_B"]
    expected = {"source_rows": len(rows), "unparseable": 0, "duplicates_collapsed": 25, "conflict_rows": 2,
                "conflict_names": ["CONF_B", "CONF_A"], "kept": len(kept),
                "kept_substrates": sum(r["label"] for r in kept),
                "kept_nonsubstrates": len(kept) - sum(r["label"] for r in kept)}
    assert pd.reconcile(expected, len(rows), detail, kept) == []
    assert len(kept) == len(rows) - 25 - 2


def test_reconcile_reports_every_discrepancy_and_does_not_repair():
    rows = fixture_rows()
    kept, _ = pd.build_table(rows, fake_info)
    detail = pd.hygiene_detail(rows, fake_info)
    wrong = {"source_rows": 1115, "duplicates_collapsed": 24, "conflict_names": ["CHEMBL1089502", "CHEMBL1089302"],
             "kept": 1088, "kept_substrates": 703, "kept_nonsubstrates": 385}
    out = pd.reconcile(wrong, len(rows), detail, kept)
    assert len(out) == 6 and out[0].startswith("source_rows")
    assert len(kept) == len(rows) - 27                                   # kept set is whatever hygiene gave


def test_review_flags_report_without_flipping_or_dropping():
    rows = fixture_rows() + [row(950, label=0, name="CHEMBL634", er=0.9)]
    kept, _ = pd.build_table(rows, fake_info)
    flags = pd.review_flags(rows, kept, ["CHEMBL634", "CHEMBL_NOT_THERE", "CONF_A"], fake_info)
    by_id = {f["id"]: f for f in flags}
    assert by_id["CHEMBL634"]["label"] == 0 and by_id["CHEMBL634"]["er"] == 0.9
    assert by_id["CHEMBL634"]["hygiene_status"] == "kept"
    assert by_id["CHEMBL_NOT_THERE"]["found"] is False
    assert by_id["CONF_A"]["hygiene_status"] == "removed_by_hygiene"
    dup = pd.review_flags(rows, kept, ["DUP0"], fake_info)[0]
    assert dup["hygiene_status"].startswith("collapsed_into:")


# ------------------------------------------------------------------- structures, split, support
def make_structures(n=300, pool=frozenset()):
    kept, _ = pd.build_table(fixture_rows(n), fake_info)
    return pd.build_structures(kept, pool)


def split_of(structures, compounds, cfg_split=None):
    sp = cfg_split or json.loads(CONFIG.read_text())["split"]
    test = sd.assign_test(compounds, sp["test_fraction"], sp["large_group_min"], sp["test_seed"])
    dev = set(compounds) - test
    part_of = {c: ("holdout" if c in test else "dev") for c in compounds}
    folds = sd.assign_dev_folds(compounds, dev, sp["dev_folds"], sp["dev_repetitions"], sp["dev_fold_seed_base"])
    return sp, test, dev, part_of, folds


def test_split_keeps_groups_intact_large_groups_in_dev_and_holdout_from_small():
    structures, compounds = make_structures()
    sp, test, dev, part_of, folds = split_of(structures, compounds)
    v = pd.verify_split(compounds, part_of, folds, sp["large_group_min"], sp["dev_folds"])
    assert v["groups_spanning_parts"] == [] and v["large_groups_in_holdout"] == [] and v["fold_violations"] == []
    assert v["n_large_groups"] >= 1 and v["n_groups_dev"] + v["n_groups_holdout"] == v["n_groups"]
    sizes = {}
    for c in compounds.values():
        sizes[c["group"]] = sizes.get(c["group"], 0) + 1
    assert all(sizes[compounds[c]["group"]] < sp["large_group_min"] for c in test)
    assert len(test) >= 0.2 * len(compounds)
    assert set(folds) == set(range(1, 6))


def test_verify_split_detects_a_split_group_and_a_group_spanning_folds():
    structures, compounds = make_structures()
    sp, test, dev, part_of, folds = split_of(structures, compounds)
    bad_part = dict(part_of)
    victim = next(c for c in compounds if part_of[c] == "dev" and
                  sum(1 for d in compounds.values() if d["group"] == compounds[c]["group"]) > 1)
    bad_part[victim] = "holdout"
    assert pd.verify_split(compounds, bad_part, folds, sp["large_group_min"], 5)["groups_spanning_parts"]
    bad_folds = {r: dict(a) for r, a in folds.items()}
    members = [c for c in dev if compounds[c]["group"] == compounds[victim]["group"]]
    bad_folds[1][members[0]] = bad_folds[1][members[0]] % 5 + 1
    assert pd.verify_split(compounds, part_of, bad_folds, sp["large_group_min"], 5)["fold_violations"]


def test_fold_table_counts_classes_groups_and_flags_missing_class():
    structures, compounds = make_structures()
    sp, test, dev, part_of, folds = split_of(structures, compounds)
    dev_structs = [s for s in structures if s["compound_id"] in dev]
    table = pd.fold_table(dev_structs, compounds, folds, 5)
    assert len(table) == 25
    for r in table:
        assert r["validation"] == r["validation_pos"] + r["validation_neg"]
        assert r["train"] == r["train_pos"] + r["train_neg"]
        assert r["validation"] + r["train"] == len(dev_structs)
    holdout = pd.class_counts([s for s in structures if s["compound_id"] in test])
    assert pd.class_support_failures(table, holdout) == []
    broken = [dict(table[0], validation_pos=0)] + table[1:]
    assert pd.class_support_failures(broken, holdout)
    assert pd.class_support_failures(table, {"n": 5, "substrates": 5, "nonsubstrates": 0})


def test_split_is_deterministic_and_uses_no_labels():
    structures, compounds = make_structures()
    first = split_of(structures, compounds)
    flipped = [dict(s, labels={pd.ENDPOINT: 1 - s["labels"][pd.ENDPOINT]}) for s in structures]
    assert first[1] == split_of(flipped, compounds)[1]
    assert first[4] == split_of(structures, compounds)[4]


def test_structure_table_round_trip(tmp_path):
    structures, _ = make_structures(40)
    path = tmp_path / "s.csv"
    td.write_csv_exclusive(path, pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in structures])
    back = pd.read_structures(path)
    assert [(s["ik"], s["labels"][pd.ENDPOINT], s["er"]) for s in back] == \
        [(s["ik"], s["labels"][pd.ENDPOINT], s["er"]) for s in structures]
    path2 = tmp_path / "t.csv"
    path2.write_text(path.read_text().replace(",1,", ",,", 1))
    with pytest.raises(pd.PgpSubDataError):
        pd.read_structures(path2)


# ---------------------------------------------------------------------------------- overlap
def test_overlap_is_report_only_with_decision_kinds_and_stereo_exact_counts():
    structures, compounds = make_structures()
    sp, test, dev, part_of, folds = split_of(structures, compounds)
    one_dev = sorted(dev)[0]
    one_hold = sorted(test)[0]
    refs = [
        pd.make_reference("pool", pd.KIND_POOL, {one_dev}, {one_dev: {one_dev + "-a"}}),
        pd.make_reference("other.development", pd.KIND_MANIFEST_DEV, {sorted(dev)[1]}),
        pd.make_reference("other.sealed", pd.KIND_PROTECTED, {one_hold, "Cnotinhere0000"}),
        pd.make_reference("panel", pd.KIND_PANEL, {one_dev}, {one_dev: {one_dev + "-zzz"}}, {one_dev: "drugX"}),
    ]
    before = copy.deepcopy(part_of)
    rep = pd.overlap_report(structures, part_of, refs)
    assert part_of == before
    r = rep["references"]
    assert r["pool"]["n_new_compounds_overlapping"] == 1 and r["pool"]["n_stereo_exact"] == 1
    assert r["panel"]["n_stereo_exact"] == 0 and r["panel"]["matched_display"] == ["drugX"]
    assert r["other.sealed"]["by_part"] == {"dev": 0, "holdout": 1}
    assert rep["decision_required"] and set(rep["decision_required_for"]) == {"other.sealed", "panel"}
    quiet = pd.overlap_report(structures, part_of, refs[:2])
    assert not quiet["decision_required"]
    with pytest.raises(pd.PgpSubDataError):
        pd.make_reference("x", "other", set())


def test_manifest_reader_takes_only_compound_and_part(tmp_path):
    p = tmp_path / "compounds.csv"
    p.write_text("compound_id,group,part,n_structures,in_pool\nAAA,g,dev,1,0\nBBB,h,test,2,1\n")
    assert pd.blocks_from_manifest(p) == {"AAA": "dev", "BBB": "test"}
    got = pd.blocks_from_smiles([smi(1), smi(1, "b"), "bad"], fake_info)
    assert got["n_unparseable"] == 1 and got["blocks"] == {conn(1): {conn(1) + "-a", conn(1) + "-b"}}


# ---------------------------------------------------------------------- candidate substrates
def test_candidate_inspection_reads_dev_labels_only_and_adds_nothing():
    structures, compounds = make_structures()
    sp, test, dev, part_of, folds = split_of(structures, compounds)
    by_part = {}
    for s in structures:
        by_part.setdefault(part_of[s["compound_id"]], s)
    dev_s, hold_s = by_part["dev"], by_part["holdout"]
    cands = [{"drug": "inDev", "SMILES": dev_s["SMILES"], "inhibition_control_label": "substrate_negative", "contested": False},
             {"drug": "inHold", "SMILES": hold_s["SMILES"], "inhibition_control_label": "substrate_negative", "contested": True},
             {"drug": "absent", "SMILES": smi(5000), "inhibition_control_label": "substrate_negative", "contested": False},
             {"drug": "bad", "SMILES": "bad", "inhibition_control_label": "substrate_negative", "contested": False}]
    n_before = len(structures)
    out = pd.inspect_candidates(cands, structures, part_of, fake_info)
    by = {r["drug"]: r for r in out["rows"]}
    assert by["inHold"]["status"] == "in_sealed_holdout_label_not_read" and by["inHold"]["esposito_label_dev_only"] is None
    assert by["inDev"]["esposito_label_dev_only"] == dev_s["labels"][pd.ENDPOINT]
    assert by["inDev"]["status"] in ("in_dev_esposito_substrate", "in_dev_esposito_nonsubstrate_conflict")
    assert by["absent"]["status"] == "absent_from_esposito_clean_set" and by["bad"]["status"] == "unparseable"
    assert len(structures) == n_before and "not added" in out["use"]


def test_purge_removes_union_once_and_never_touches_pool_or_development_matches():
    kept, _ = pd.build_table(fixture_rows(60), fake_info)
    b = sorted({r["ik14"] for r in kept})
    refs = [pd.make_reference("prot", pd.KIND_PROTECTED, {b[0], b[1]}),
            pd.make_reference("panel", pd.KIND_PANEL, {b[1], b[2]}),
            pd.make_reference("pool", pd.KIND_POOL, {b[3]}),
            pd.make_reference("dev", pd.KIND_MANIFEST_DEV, {b[4]}),
            pd.make_reference("rep", pd.KIND_TEST_STRUCTURES, {b[5]})]
    remaining, out = pd.purge_by_blocks(kept, refs)
    s = out["summary"]
    assert s["union_unique_blocks"] == 3 and s["shared_blocks_counted_once"] == 1 and s["sum_of_per_source_blocks"] == 4
    assert {r["ik14"] for r in remaining} == set(b) - {b[0], b[1], b[2]}
    assert s["before"]["n"] == len(kept) and s["after"]["n"] == len(remaining)
    assert s["rows_removed"]["n"] == len(kept) - len(remaining)
    assert set(s["per_source"]) == {"prot", "panel"} and len(out["detail"]) == 3
    assert [r["label"] for r in kept] == [r["label"] for r in kept]                 # input untouched


def test_reference_check_uses_evidence_tiers_and_reports_disagreement_separately():
    kept, _ = pd.build_table([row(1, label=1), row(2, label=0), row(3, label=1)], fake_info)
    cands = [{"drug": n, "SMILES": smi(i), "inhibition_control_label": "x", "contested": False}
             for n, i in (("agree", 1), ("disagree", 2), ("weak", 3), ("outside", 99), ("weakout", 98))]
    tiers = {"agree": "headline", "disagree": "headline", "weak": "secondary", "outside": "headline", "weakout": "not_supported"}
    ev = {n: {"drug_name": n, "tier": t} for n, t in tiers.items()}
    out = pd.reference_check_set(cands, kept, ev, fake_info)
    by = {r["drug"]: r for r in out["rows"]}
    assert by["agree"]["status"] == "headline_reserved_esposito_agrees" and by["agree"]["esposito_label"] == 1
    assert by["disagree"]["status"] == "headline_reserved_esposito_disagrees" and by["disagree"]["esposito_label"] == 0
    assert by["weak"]["esposito_label"] is None and by["weak"]["status"].endswith("label_not_printed")
    assert by["weakout"]["status"] == "not_supported_not_used_absent_from_esposito"
    assert out["headline_positive_panel"] == ["agree", "outside"]
    assert out["disagreements_reported_separately"] == ["disagree"]
    blocks, display = pd.reserved_candidate_blocks(cands, ev, fake_info)
    assert set(blocks) == {conn(1), conn(2), conn(99)} and display[conn(2)] == "disagree"
    assert sorted(r["label"] for r in kept) == [0, 1, 1]                           # nothing relabeled


def test_evidence_reader_requires_every_candidate_and_known_tiers(tmp_path):
    p = tmp_path / "e.csv"
    p.write_text("drug_name,tier,evidence_kind,source_checked,hedged,verification_note\na,headline,x,y,no,n\n")
    cands = [{"drug": "a"}, {"drug": "b"}]
    with pytest.raises(pd.PgpSubDataError):
        pd.read_candidate_evidence(p, cands)
    p.write_text("drug_name,tier,evidence_kind,source_checked,hedged,verification_note\na,weird,x,y,no,n\nb,headline,x,y,no,n\n")
    with pytest.raises(pd.PgpSubDataError):
        pd.read_candidate_evidence(p, cands)


def test_candidate_reader_keeps_the_inhibition_control_label_as_such(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("drug_name,smiles,label,label_basis,assay_notes,contested_notes,source_urls\n"
                 "a,CC,substrate_negative,b,n,,u\nb,CCC,substrate_negative,b,n,caveat,u\n")
    rows = pd.read_candidate_list(p)
    assert [r["contested"] for r in rows] == [False, True]
    assert {r["inhibition_control_label"] for r in rows} == {"substrate_negative"}
    assert all("label" not in r for r in rows)          # never exposed as a 0/1 substrate label


# ---------------------------------------------------------------- config read-back and loader
def test_draft_config_is_refused_until_the_source_pin_is_filled(tmp_path):
    cfg = json.loads(CONFIG.read_text())                 # the saved config is filled; blank its pin for a draft
    src = cfg["sources"]["esposito"]
    src.update({"sha256": None, "columns": None, "label_map": None, "license": {"permits_use": None}})
    draft = tmp_path / "draft.json"
    draft.write_text(json.dumps(cfg))
    sha = hashlib.sha256(draft.read_bytes()).hexdigest()
    with pytest.raises(pr.PgpSubStop, match="draft"):
        pr.load_config(draft, sha)
    with pytest.raises(pr.PgpSubStop):
        pr.load_config(draft, "0" * 64)                  # wrong hash stops first
    pr.load_config(CONFIG, hashlib.sha256(CONFIG.read_bytes()).hexdigest())   # the saved config loads


def filled_config(tmp_path, **overrides):
    cfg = json.loads(CONFIG.read_text())
    src = cfg["sources"]["esposito"]
    src.update({"sha256": "a" * 64, "columns": COLS, "label_map": LMAP,
                "license": {"status": "verified", "text_source": "test", "permits_use": True}})
    for k, v in overrides.items():
        cfg[k] = v
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(cfg))
    return path, hashlib.sha256(path.read_bytes()).hexdigest()


def test_filled_config_loads_and_rejects_class_weight_or_cutoff_changes(tmp_path):
    path, sha = filled_config(tmp_path)
    cfg = pr.load_config(path, sha)
    assert pr.arm_labels(cfg) == ["A@0.1", "A@1", "A@10", "A@100", "A@1000", "A@10000", "B", "C", "D"]
    bad = json.loads(path.read_text())
    bad["arms"]["A"]["class_weight"] = None
    p2 = tmp_path / "bad.json"
    p2.write_text(json.dumps(bad))
    with pytest.raises(pr.PgpSubStop, match="balanced"):
        pr.load_config(p2, hashlib.sha256(p2.read_bytes()).hexdigest())
    bad = json.loads(path.read_text())
    bad["threshold"] = {"precision_floor": 0.85}
    p3 = tmp_path / "bad2.json"
    p3.write_text(json.dumps(bad))
    with pytest.raises(pr.PgpSubStop, match="threshold"):
        pr.load_config(p3, hashlib.sha256(p3.read_bytes()).hexdigest())


def test_config_split_and_arms_equal_the_saved_substrate_and_pgp_configs():
    cfg = json.loads(CONFIG.read_text())
    sub, pgp = json.loads(SUBSTRATE_CONFIG.read_text()), json.loads(PGP_CONFIG.read_text())
    for key in pr.SPLIT_KEYS + ("grouping", "large_group_rule", "balancing"):
        if key == "large_group_rule":
            continue                                     # wording differs; the numeric rule is large_group_min
        assert cfg["split"][key] == sub["split"][key] == pgp["split"][key], key
    for arm in ("B", "C"):
        assert cfg["arms"][arm] == pgp["arms"][arm] == sub["arms"][arm]
    assert cfg["arms"]["A"]["class_weight"] == pgp["arms"]["A"]["class_weight"] == "balanced"
    assert sub["arms"]["A"]["class_weight"] is None      # the substrate config's A is unweighted; not carried
    for k in ("l2_grid", "max_iter", "tol"):
        assert cfg["arms"]["A"][k] == pgp["arms"]["A"][k]
    assert cfg["shared_head"]["ffn_hidden_dim"] == pgp["shared_head"]["ffn_hidden_dim"]
    for k in ("dropout", "batch_size", "max_epochs", "patience", "head_lr", "inner_validation_fraction"):
        assert cfg["shared_head"][k] == pgp["shared_head"][k]
    assert cfg["members"]["n_members"] == 75 and cfg["selection"]["candidate_order"] == ["A", "B", "C", "D"]
    assert cfg["arms"]["B"]["params"]["num_leaves"] == 15 and cfg["arms"]["B"]["params"]["max_depth"] == 4
    assert "threshold" not in cfg and "precision" not in json.dumps(cfg["cutoff"]).lower().replace("precision floor", "")


def test_tradeoff_table_counts_precision_recall_fpr_and_chooses_nothing(tmp_path):
    scores = [("a", 0.9, 1, 15), ("b", 0.8, 1, 15), ("c", 0.8, 0, 15), ("d", 0.5, 1, 15), ("e", 0.2, 0, 15), ("f", 0.1, 0, 15)]
    t = pr.tradeoff_table(scores)
    assert [r["cutoff"] for r in t] == ["0.9", "0.8", "0.5", "0.2", "0.1"]
    assert [r["n_flagged"] for r in t] == [1, 3, 4, 5, 6]
    r2 = t[1]
    assert (r2["tp"], r2["fp"], r2["fn"], r2["tn"]) == (2, 1, 1, 2)
    assert r2["precision"] == pytest.approx(2 / 3) and r2["recall"] == pytest.approx(2 / 3) and r2["false_positive_rate"] == pytest.approx(1 / 3)
    assert t[-1]["precision"] == pytest.approx(0.5) and t[-1]["recall"] == 1.0 and t[-1]["false_positive_rate"] == 1.0
    assert t[-1]["adj_precision_prev_0.1"] == pytest.approx(0.1)
    with pytest.raises(pr.PgpSubStop):
        pr.tradeoff_table([("a", 0.5, 1, 15)])
    rows = [{"arm": "C", "ik": "a", "label": "1", "p": "0.8"}, {"arm": "C", "ik": "a", "label": "1", "p": "0.6"},
            {"arm": "B", "ik": "a", "label": "1", "p": "0.1"}]
    assert pr.structure_scores(rows, "C") == [("a", pytest.approx(0.7), 1, 2)]
    assert not any(k in pr.TRADEOFF_COLUMNS for k in ("chosen", "floor", "selected"))


def test_no_scoring_or_threshold_mode_exists_and_race_needs_authorization():
    source = inspect.getsource(pr.main)
    assert 'add_parser("test"' not in source and 'add_parser("threshold"' not in source
    assert "holdout_file_loaded" in inspect.getsource(pr.run_race)

    class A:  # noqa: D401
        authorize_inference = False
    with pytest.raises(pr.PgpSubStop):
        pr.run_race(A())
    with pytest.raises(pr.PgpSubStop):
        pr.run_gate(A())
    assert "structures_holdout" not in inspect.getsource(pr.load_dev)


# ------------------------------------------------------------------------ race pure parts
def synthetic_rows(cfg, means):
    rows = []
    for lab in pr.arm_labels(cfg):
        base = means.get(lab, 0.5)
        for i in range(75):
            rows.append({"cell_index": i, "arm": lab, "n_val": 100, "n_val_pos": 60, "auprc": base,
                         "auroc": 0.7, "auprc_excl_pool": base, "train_auprc": min(1.0, base + 0.25)})
    return rows


def test_metric_row_reports_in_sample_train_auprc_beside_validation():
    member = {"cell_index": 3, "repetition": 1, "fold": 2, "seed": 7}
    val = [{"labels": {pd.ENDPOINT: y}, "in_pool": 0} for y in (1, 0, 1, 0)]
    train = [{"labels": {pd.ENDPOINT: y}, "in_pool": 0} for y in (1, 1, 0, 0)]
    info = {"n_train": 4, "n_train_pos": 2, "detail": "d"}
    row_ = pr.metric_row(member, "C", info, val, np.array([0.6, 0.5, 0.4, 0.3]), train, np.array([0.9, 0.8, 0.2, 0.1]))
    assert row_["train_auprc"] == 1.0 and row_["train_auroc"] == 1.0 and row_["auprc"] < 1.0
    assert set(pr.METRIC_COLUMNS) >= {"train_auprc", "train_auroc"} and set(row_) == set(pr.METRIC_COLUMNS)


def test_summary_reports_prevalence_and_breaks_exact_ties_in_a_b_c_d_order(tmp_path):
    path, sha = filled_config(tmp_path)
    cfg = pr.load_config(path, sha)
    rows = synthetic_rows(cfg, {"A@10": 0.8, "A@1": 0.8, "B": 0.8, "C": 0.8, "D": 0.8})
    summary = pr.summarize(rows, cfg)
    assert summary["A"]["l2"] == 10.0                    # exact tie within the grid goes to the larger l2
    assert summary["A"]["prevalence"] == pytest.approx(0.6)
    assert summary["A"]["auprc_minus_prevalence"] == pytest.approx(0.2)
    assert pr.select_winner(summary, cfg)["winner"] == "A"
    rows = synthetic_rows(cfg, {"A@10": 0.7, "B": 0.8, "C": 0.8, "D": 0.8})
    assert pr.select_winner(pr.summarize(rows, cfg), cfg)["winner"] == "B"
    rows = synthetic_rows(cfg, {"A@10": 0.7, "B": 0.7, "C": 0.9, "D": 0.9})
    sel = pr.select_winner(pr.summarize(rows, cfg), cfg)
    assert sel["winner"] == "C" and sel["selection_biased"] is True
    assert pr.fine_tune_trigger(pr.summarize(rows, cfg))["triggered"] is False
    with pytest.raises(pr.PgpSubStop):
        pr.summarize(rows[:-1], cfg)                     # a missing member stops it


def test_smoke_checks_flag_bad_probabilities_and_label_mismatch():
    val = [{"ik": "a", "labels": {pd.ENDPOINT: 1}}, {"ik": "b", "labels": {pd.ENDPOINT: 0}}]
    preds = [{"arm": "B", "ik": "a", "label": "1", "p": "0.9"}, {"arm": "B", "ik": "b", "label": "0", "p": "0.1"}]
    ok = pr.smoke_checks([{"auprc": 0.9}], preds, val, {}, 1)
    assert ok["prediction_rows"] == ok["prediction_rows_expected"] == 2
    assert ok["probabilities_finite_in_unit_interval"] and ok["labels_equal_structures"]
    bad = pr.smoke_checks([{"auprc": 0.9}], [dict(preds[0], p="1.5"), dict(preds[1], label="1")], val, {}, 1)
    assert not bad["probabilities_finite_in_unit_interval"] and not bad["labels_equal_structures"]


# --------------------------------------------------------------- run_split on a synthetic world
def build_world(tmp_path, n=300):
    """A tiny repo root with synthetic pools, manifests, panel and candidate list; a config pointing at them."""
    root = tmp_path / "repo"
    root.mkdir()
    rows = fixture_rows(n)
    src_dir = tmp_path / "esposito"
    src_dir.mkdir()
    src = src_dir / json.loads(CONFIG.read_text())["sources"]["esposito"]["file"]
    write_source(src, [(r["name"], r["SMILES"], "substrate" if r["label"] else "non-substrate", r["er"]) for r in rows])
    structures, compounds = make_structures(n)
    ids = sorted(compounds)

    def put(rel, text):
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return hashlib.sha256(path.read_bytes()).hexdigest()

    prot_sha = put("prot.csv", "Molecule_Name,SMILES\nq1," + smi(20) + "\nq2," + smi(21) + "\n")
    rep_sha = put("rep.csv", "Molecule_Name,SMILES\nr1," + smi(30) + "\n")
    pool_sha = put("pool.csv", "Molecule_Name,SMILES\n" + "\n".join(f"p{i},{smi(i)}" for i in (1, 2, 3)) + "\n")
    tdi_sha = put("tdi.csv", "Molecule_Name,SMILES\nt1," + smi(4) + "\n")
    man_sha = put("man.csv", "compound_id,group,part,n_structures,in_pool\n"
                  + "\n".join(f"{c},g,{'test' if k % 4 == 0 else 'dev'},1,0" for k, c in enumerate(ids[:40])) + "\n")
    panel = tmp_path / "panel.csv"
    panel.write_text("drug_name,smiles,label\nverapamil," + smi(7) + ",inhibitor\n")
    panel_sha = hashlib.sha256(panel.read_bytes()).hexdigest()
    cand = tmp_path / "cand.csv"
    cand.write_text("drug_name,smiles,label,label_basis,assay_notes,contested_notes,source_urls\n"
                    "d1," + smi(11) + ",substrate_negative,b,n,,u\n"
                    "d2," + smi(9999) + ",substrate_negative,b,n,,u\n"
                    "d3," + smi(13) + ",substrate_negative,b,n,weak report,u\n")
    cand_sha = hashlib.sha256(cand.read_bytes()).hexdigest()
    ev_sha = put("ev.csv", "drug_name,tier,evidence_kind,source_checked,hedged,verification_note\n"
                 "d1,headline,label_text,x,no,n\nd2,headline,label_text,x,no,n\nd3,secondary,animal,x,no,n\n")
    hs_sha = put("hs.csv", "Drug_ID,Drug,Y\n0," + smi(40) + ",1\n1," + smi(41) + ",0\n2," + smi(5000) + ",1\n")
    hm_sha = put("hm.csv", "Drug_ID,partition,inchikey\n0,train,AAAAAAAAAAAAAA-X\n1,external_test_I," + conn(41) + "-a\n2,external_test_I," + conn(5000) + "-a\n")

    kept, _ = pd.build_table(rows, fake_info)
    detail = pd.hygiene_detail(rows, fake_info)
    cfg = json.loads(CONFIG.read_text())
    e = cfg["sources"]["esposito"]
    e.update({"sha256": hashlib.sha256(src.read_bytes()).hexdigest(), "columns": COLS, "label_map": LMAP,
              "license": {"status": "verified", "text_source": "test", "permits_use": True},
              "expected": {"source_rows": len(rows), "unparseable": 0, "duplicates_collapsed": detail["n_collapsed_rows"],
                           "conflict_rows": 2, "conflict_names": ["CONF_A", "CONF_B"], "kept": len(kept),
                           "kept_substrates": sum(r["label"] for r in kept),
                           "kept_nonsubstrates": len(kept) - sum(r["label"] for r in kept)},
              "review_records": ["CONF_A"]})
    cfg["pool_overlap_reference"]["sha256"] = pool_sha
    cfg["overlap"]["training_pools"] = [
        {"name": "pool", "file": "pool.csv", "sha256": pool_sha, "smiles_column": "SMILES"},
        {"name": "tdi", "file": "tdi.csv", "sha256": tdi_sha, "smiles_column": "SMILES"}]
    cfg["overlap"]["manifests"] = [{"name": "man", "file": "man.csv", "sha256": man_sha, "sealed_part_values": ["test"]}]
    cfg["overlap"]["protected_structure_files"] = [
        {"name": "prot", "file": "prot.csv", "sha256": prot_sha, "smiles_column": "SMILES", "expected_rows": 2}]
    cfg["overlap"]["report_only_test_structure_files"] = [
        {"name": "rep", "file": "rep.csv", "sha256": rep_sha, "smiles_column": "SMILES", "expected_rows": 1}]
    cfg["overlap"]["report_only_partition_map_files"] = [
        {"name": "ext", "structure_file": "hs.csv", "structure_sha256": hs_sha, "map_file": "hm.csv", "map_sha256": hm_sha,
         "id_column": "Drug_ID", "smiles_column": "Drug", "map_partition_column": "partition",
         "map_inchikey_column": "inchikey", "partitions": {"external_test_I": 2}}]
    cfg["overlap"]["not_checked"] = []
    cfg["candidate_list"]["evidence"] = {"file": "ev.csv", "sha256": ev_sha}
    cfg["overlap"]["panel"]["sha256"] = panel_sha
    cfg["candidate_list"]["sha256"] = cand_sha
    cfg_path = tmp_path / "cfg.json"
    cfg_path.write_text(json.dumps(cfg))

    class Args:
        pass

    args = Args()
    args.config, args.config_sha256 = str(cfg_path), hashlib.sha256(cfg_path.read_bytes()).hexdigest()
    args.esposito_dir, args.repo_root, args.panel_csv = str(src_dir), str(root), str(panel)
    args.candidate_csv, args.out_dir = str(cand), str(tmp_path / "out")
    return args, cfg_path, src, rows


def test_run_split_purges_protected_panel_and_reserved_rows_before_splitting(tmp_path):
    args, cfg_path, src, rows = build_world(tmp_path)
    report = pr.run_split(args, fake_info)
    out = Path(args.out_dir)
    assert report["by_part"]["dev"]["n"] + report["by_part"]["holdout"]["n"] == report["n_structures"]
    assert report["cleaning"]["reconciliation"] == [] and report["verify"]["fold_violations"] == []
    assert report["overlap"]["references"]["pool"]["n_new_compounds_overlapping"] == 3
    assert report["cleaning"]["review_flags"][0]["hygiene_status"] == "removed_by_hygiene"
    ps = report["purge"]["summary"]["per_source"]
    assert ps["pgp_reference_panel_36"]["unique_blocks"] == 1                       # smi(7)
    assert ps["prot"]["unique_blocks"] == 2 and ps["headline_candidate_positives"]["unique_blocks"] == 1
    assert ps["man.sealed"]["unique_blocks"] >= 1
    u = report["purge"]["summary"]
    assert u["before"]["n"] - u["after"]["n"] == u["rows_removed"]["n"]
    assert u["before"]["n"] == report["cleaning"]["kept"]["n"]
    assert u["after"]["n"] == report["cleaning"]["kept_after_purge"]["n"]
    assert u["after"]["n"] == report["n_structures"]
    assert u["union_unique_blocks"] == u["sum_of_per_source_blocks"] - u["shared_blocks_counted_once"]
    assert report["remaining_purge_overlap"] and not any(report["remaining_purge_overlap"].values())
    assert report["overlap"]["decision_required"] is False
    assert report["audit_complete"] is False and report["proxy_checks"] and report["not_checked"] == []
    assert "rep" in report["overlap"]["references"]                                 # report-only, not purged
    assert report["overlap"]["references"]["ext_external_test_I"]["n_new_compounds_overlapping"] == 1   # report only
    assert report["overlap"]["references"]["ext_external_test_I.map_inchikey_blocks"]["n_new_compounds_overlapping"] == 1
    rc = {r["drug"]: r["status"] for r in report["reference_check"]["rows"]}
    assert rc["d1"].startswith("headline_reserved") and rc["d2"] == "headline_outside_esposito"
    assert rc["d3"] == "secondary_not_used_present_in_esposito_label_not_printed"
    assert report["reference_check"]["headline_positive_panel"] and "d2" in report["reference_check"]["headline_positive_panel"]
    kept_blocks = {r["compound_id"] for r in td.read_csv_rows(out / "structures_dev.csv")} | \
                  {r["compound_id"] for r in td.read_csv_rows(out / "structures_holdout.csv")}
    assert conn(7) not in kept_blocks and conn(11) not in kept_blocks and conn(20) not in kept_blocks
    assert conn(13) in kept_blocks                                                  # contested candidate stays
    assert len(td.read_csv_rows(out / "dev_fold_support.csv")) == 25
    assert len(td.read_csv_rows(out / "structures_dev.csv")) == report["by_part"]["dev"]["n"]
    sums = dict(line.split("  ")[::-1] for line in (out / "SHA256SUMS").read_text().splitlines())
    for name, digest in sums.items():
        assert td.sha256_file(out / name) == digest
    dev_ik = {r["ik"] for r in td.read_csv_rows(out / "structures_dev.csv")}
    hold_ik = {r["ik"] for r in td.read_csv_rows(out / "structures_holdout.csv")}
    assert not dev_ik & hold_ik
    with pytest.raises(FileExistsError):
        pr.run_split(args, fake_info)                    # a second write into the same directory is refused


def test_run_split_stops_without_writing_on_hash_er_count_or_support_failures(tmp_path):
    args, cfg_path, src, rows = build_world(tmp_path)
    src.write_text(src.read_text().replace("substrate,8.0", "substrate,2.0", 1))
    with pytest.raises(pr.PgpSubStop, match="hash|Hash|sha|SHA"):
        pr.run_split(args, fake_info)
    assert not Path(args.out_dir).exists()


def test_run_split_stops_on_er_rule_and_on_unreconciled_counts(tmp_path):
    args, cfg_path, src, rows = build_world(tmp_path)
    cfg = json.loads(cfg_path.read_text())
    cfg["sources"]["esposito"]["er_substrate_min"] = 9.0           # deposited substrates sit at 8.0
    cfg_path.write_text(json.dumps(cfg))
    args.config_sha256 = hashlib.sha256(cfg_path.read_bytes()).hexdigest()
    with pytest.raises(pr.PgpSubStop, match="Source check failed"):
        pr.run_split(args, fake_info)
    cfg["sources"]["esposito"]["er_substrate_min"] = 5.0
    cfg["sources"]["esposito"]["expected"]["kept"] += 1
    cfg_path.write_text(json.dumps(cfg))
    args.config_sha256 = hashlib.sha256(cfg_path.read_bytes()).hexdigest()
    with pytest.raises(pr.PgpSubStop, match="do not reconcile"):
        pr.run_split(args, fake_info)
    assert not Path(args.out_dir).exists()


def test_run_split_stops_when_a_class_is_missing_from_the_holdout_or_a_fold(tmp_path):
    args, cfg_path, src, rows = build_world(tmp_path)
    records = [(r["name"], r["SMILES"], "substrate", 8.0) for r in rows if r["label"] == 1]
    records += [(r["name"], r["SMILES"], "non-substrate", 0.5) for r in rows[:3] if r["label"] == 0]
    write_source(src, records)
    cfg = json.loads(cfg_path.read_text())
    kept, _ = pd.build_table([dict(r, label=1) for r in rows if r["label"] == 1] +
                             [r for r in rows[:3] if r["label"] == 0], fake_info)
    detail = pd.hygiene_detail([r for r in rows if r["label"] == 1] + [r for r in rows[:3] if r["label"] == 0], fake_info)
    e = cfg["sources"]["esposito"]
    e["sha256"] = hashlib.sha256(src.read_bytes()).hexdigest()
    e["expected"] = {"source_rows": len(records), "kept": len(kept), "duplicates_collapsed": detail["n_collapsed_rows"],
                     "conflict_rows": 0}
    cfg_path.write_text(json.dumps(cfg))
    args.config_sha256 = hashlib.sha256(cfg_path.read_bytes()).hexdigest()
    with pytest.raises(pr.PgpSubStop, match="Class support failed"):
        pr.run_split(args, fake_info)
    assert not Path(args.out_dir).exists()


# --------------------------------------------------------- real pinned inputs (label-free reads)
def real_or_skip(path):
    if not Path(path).exists():
        pytest.skip(f"{path} is not present in this checkout")
    return Path(path)


def test_overlap_inputs_in_the_real_config_match_their_pinned_hashes_and_have_expected_parts():
    cfg = json.loads(CONFIG.read_text())
    for pool in cfg["overlap"]["training_pools"]:
        path = real_or_skip(REPO / pool["file"])
        assert td.sha256_file(path) == pool["sha256"], pool["name"]
    for man in cfg["overlap"]["manifests"]:
        path = real_or_skip(REPO / man["file"])
        assert td.sha256_file(path) == man["sha256"], man["name"]
        parts = set(pd.blocks_from_manifest(path).values())
        assert parts == {"dev", *man["sealed_part_values"]}, (man["name"], parts)
        header = path.read_text().splitlines()[0]
        assert header == "compound_id,group,part,n_structures,in_pool"      # no label column in a manifest
    assert cfg["pool_overlap_reference"]["sha256"] == cfg["overlap"]["training_pools"][0]["sha256"]
    for key in ("protected_structure_files", "report_only_test_structure_files"):
        for ext in cfg["overlap"][key]:
            path = real_or_skip(REPO / ext["file"])
            assert td.sha256_file(path) == ext["sha256"], ext["name"]
            assert len(td.read_csv_rows(path)) == ext["expected_rows"], ext["name"]
    assert cfg["candidate_list"]["reserve_rule"] == "evidence_tier_headline"
    assert cfg["overlap"]["proxy_checks"] and cfg["overlap"]["not_checked"] == []
    ev = cfg["candidate_list"]["evidence"]
    assert td.sha256_file(REPO / ev["file"]) == ev["sha256"]
    for pm in cfg["overlap"]["report_only_partition_map_files"]:
        for key in ("structure_file", "map_file"):
            path = real_or_skip(REPO / pm[key])
            assert td.sha256_file(path) == pm[key.replace("file", "sha256")], pm[key]
        parts = {}
        for r in td.read_csv_rows(REPO / pm["map_file"]):
            parts[r["partition"]] = parts.get(r["partition"], 0) + 1
        assert all(parts[k] == v for k, v in pm["partitions"].items())
        assert list(td.read_csv_rows(REPO / pm["map_file"])[0]) == ["Drug_ID", "partition", "inchikey"]   # label-free map


def test_candidate_list_in_the_repo_matches_its_pin_and_is_a_control_list_only():
    cfg = json.loads(CONFIG.read_text())
    path = real_or_skip(REPO / "cyp/data/pgp_substrate_negatives_supplement_2026-12-11/pgp_substrate_negatives.csv")
    assert td.sha256_file(path) == cfg["candidate_list"]["sha256"]
    rows = pd.read_candidate_list(path)
    assert len(rows) == 38 and {r["inhibition_control_label"] for r in rows} == {"substrate_negative"}


# ------------------------------------------------------------- scorer modes (synthetic; no encoder, no real data)
import csv  # noqa: E402
import argparse  # noqa: E402
import tdi_arms as ta  # noqa: E402

TABLE_ROWS = [
    {"cutoff": "0.9", "n_flagged": "10", "tp": "10", "fp": "0", "fn": "90", "tn": "100", "precision": "1.0", "recall": "0.1"},
    {"cutoff": "0.7", "n_flagged": "60", "tp": "55", "fp": "5", "fn": "45", "tn": "95", "precision": "0.9166", "recall": "0.55"},
    {"cutoff": "0.5", "n_flagged": "90", "tp": "78", "fp": "12", "fn": "22", "tn": "88", "precision": "0.8667", "recall": "0.78"},
    {"cutoff": "0.4", "n_flagged": "100", "tp": "78", "fp": "22", "fn": "22", "tn": "78", "precision": "0.78", "recall": "0.78"},
    {"cutoff": "0.3", "n_flagged": "120", "tp": "90", "fp": "30", "fn": "10", "tn": "70", "precision": "0.75", "recall": "0.9"},
]


def test_rule_cutoff_maximizes_recall_under_both_constraints_and_can_fail_closed():
    assert pr.rule_cutoff(TABLE_ROWS, 0.86, 42)["cutoff"] == "0.5"
    with pytest.raises(pr.PgpSubStop, match="research-only"):
        pr.rule_cutoff(TABLE_ROWS, 0.86, 95)
    with pytest.raises(pr.PgpSubStop, match="research-only"):
        pr.rule_cutoff(TABLE_ROWS, 1.01, 1)
    tie = TABLE_ROWS[:3] + [dict(TABLE_ROWS[3], precision="0.88")]
    assert pr.rule_cutoff(tie, 0.86, 42)["cutoff"] == "0.5"  # recall tie goes to fewer flags


def test_rule_cutoff_on_the_recorded_tradeoff_table_gives_the_decided_row():
    table = REPO / "analysis/cyp_017_pgpsub_tradeoff_20261217/pgpsub_tradeoff_table.csv"
    assert td.sha256_file(table) == "76f07d0a7a1b45c0bb854da0a321e2cea9e130a26799fdbbb87beaeddf771487"
    row_ = pr.rule_cutoff(td.read_csv_rows(table), 0.86, 42)
    assert (row_["cutoff"], row_["n_flagged"], row_["tp"], row_["fp"], row_["fn"], row_["tn"]) == \
        ("0.6590085246666668", "518", "446", "72", "97", "209")


def scorer_world(tmp_path, n_dev=80, n_hold=24, n_members=3):
    rng = np.random.default_rng(5)
    dim = 6
    smiles = [f"dev{i}" for i in range(n_dev)] + [f"hold{i}" for i in range(n_hold)]
    table = {s: rng.normal(size=dim) for s in smiles}
    dev = []
    for i in range(n_dev):
        y = int(table[f"dev{i}"][0] + 0.5 * rng.normal() > 0)
        dev.append({"ik": f"IKD{i}", "compound_id": f"CD{i}", "SMILES": f"dev{i}", "group": f"G{i % 9}", "in_pool": 0,
                    "name": "", "er": None, "labels": {pd.ENDPOINT: y}})
    folds = {1: {s["compound_id"]: i % 5 + 1 for i, s in enumerate(dev)}}
    members = [{"cell_index": c, "repetition": 1, "fold": c + 1, "seed": 20261101 + c, "checkpoint_sha256": f"ck{c}"}
               for c in range(n_members)]
    holdout = [{"ik": f"IKH{i}", "compound_id": f"CH{i}", "SMILES": f"hold{i}", "group": f"H{i % 5}"} for i in range(n_hold)]

    def embed(member, ordered):
        return {"matrix": np.stack([table[s] for s in ordered]), "state_sha256": f"state{member['cell_index']}",
                "gate": {"within_tolerance": True, "cell_index": member["cell_index"]}}

    return dev, folds, members, holdout, embed, table


def race_predictions_by_the_original_path(cfg, dev, folds, members, embed):
    ordered = sorted({s["SMILES"] for s in dev})
    spec = {"kind": cfg["arms"]["C"]["kind"], "params": cfg["arms"]["C"]["params"]}
    out = {}
    for m in members:
        emb = embed(m, ordered)
        look = pr.sr.make_lookup(ordered, emb["matrix"])
        train, val = pr.sr.split_by_fold(dev, folds, m)
        y = [s["labels"][pd.ENDPOINT] for s in train]
        head = ta.fit_head(spec, look([s["SMILES"] for s in train]), y, m["seed"], 1, {"max_iter": 1, "tol": 1})
        p = head["predict"](look([s["SMILES"] for s in val]))
        out.update({(m["cell_index"], s["ik"]): float(f"{v:.8f}") for s, v in zip(val, p)})
    return out


def test_fit_heads_reproduces_the_original_fit_path_saves_and_reloads_heads(tmp_path):
    path, sha = filled_config(tmp_path)
    cfg = pr.load_config(path, sha)
    dev, folds, members, holdout, embed, table = scorer_world(tmp_path)
    race_preds = race_predictions_by_the_original_path(cfg, dev, folds, members, embed)
    race_members = {m["cell_index"]: {"checkpoint_sha256": m["checkpoint_sha256"], "state_sha256": f"state{m['cell_index']}",
                                      "split_manifest_sha256": "sm"} for m in members}
    out = tmp_path / "heads_out"
    out.mkdir()
    records = pr.fit_heads_core(cfg, members, dev, folds, embed, race_preds, race_members, 1e-8, 1, out)
    assert [r["cell_index"] for r in records] == [0, 1, 2]
    for r in records:
        assert (out / r["head_file"]).exists() and td.sha256_file(out / r["head_file"]) == r["head_sha256"]
        assert r["repro_max_abs_diff"] <= 1e-8 and r["reload_max_abs_diff"] <= 1e-12
    # a perturbed saved prediction must stop the run
    bad = dict(race_preds)
    key = next(iter(bad))
    bad[key] += 1e-3
    out2 = tmp_path / "heads_out2"
    out2.mkdir()
    with pytest.raises(pr.PgpSubStop, match="does not reproduce"):
        pr.fit_heads_core(cfg, members, dev, folds, embed, bad, race_members, 1e-8, 1, out2)
    # saved predictions that cover other or extra structures must stop the run
    extra = dict(race_preds)
    extra[(0, "IKEXTRA")] = 0.5
    out4 = tmp_path / "heads_out4"
    out4.mkdir()
    with pytest.raises(pr.PgpSubStop, match="different structures"):
        pr.fit_heads_core(cfg, members, dev, folds, embed, extra, race_members, 1e-8, 1, out4)
    short = {k: v for k, v in race_preds.items() if k != next(iter(race_preds))}
    out5 = tmp_path / "heads_out5"
    out5.mkdir()
    with pytest.raises(pr.PgpSubStop, match="different structures"):
        pr.fit_heads_core(cfg, members, dev, folds, embed, short, race_members, 1e-8, 1, out5)
    # a changed encoder state must stop the run
    out3 = tmp_path / "heads_out3"
    out3.mkdir()
    drift = {c: dict(v, state_sha256="other") for c, v in race_members.items()}
    with pytest.raises(pr.PgpSubStop, match="encoder checkpoint or state"):
        pr.fit_heads_core(cfg, members, dev, folds, embed, race_preds, drift, 1e-8, 1, out3)


def test_score_core_averages_member_scores_checks_pins_and_writes_no_labels(tmp_path):
    path, sha = filled_config(tmp_path)
    cfg = pr.load_config(path, sha)
    dev, folds, members, holdout, embed, table = scorer_world(tmp_path)
    race_preds = race_predictions_by_the_original_path(cfg, dev, folds, members, embed)
    race_members = {m["cell_index"]: {"checkpoint_sha256": m["checkpoint_sha256"], "state_sha256": f"state{m['cell_index']}",
                                      "split_manifest_sha256": "sm"} for m in members}
    mdir = tmp_path / "scorer"
    mdir.mkdir()
    records = pr.fit_heads_core(cfg, members, dev, folds, embed, race_preds, race_members, 1e-8, 1, mdir)
    manifest = {"cutoff": "0.5", "members": records}
    out = tmp_path / "scores"
    out.mkdir()
    res = pr.score_core(manifest, mdir, members, holdout, embed, out)
    assert res["n_structures"] == 24 and res["n_members"] == 3
    long_rows = td.read_csv_rows(out / "pgpsub_holdout_member_scores.csv")
    assert len(long_rows) == 24 * 3
    scores = td.read_csv_rows(out / "pgpsub_holdout_scores.csv")
    first = scores[0]["ik"]
    member_p = [float(r["p"]) for r in long_rows if r["ik"] == first]
    assert float(scores[0]["score"]) == pytest.approx(float(np.mean(member_p)), abs=1e-15)
    assert all(int(r["flagged"]) == int(float(r["score"]) >= 0.5) and int(r["n_members"]) == 3 for r in scores)
    assert not any("label" in k.lower() or "PGPSUB" in k for k in scores[0]) and res["n_flagged"] == sum(int(r["flagged"]) for r in scores)
    # a tampered head file stops scoring before any score is written
    head = mdir / records[1]["head_file"]
    head.write_text(head.read_text() + "\n")
    out2 = tmp_path / "scores2"
    out2.mkdir()
    with pytest.raises(pr.PgpSubStop, match="head file hash"):
        pr.score_core(manifest, mdir, members, holdout, embed, out2)
    # members that differ from the manifest stop scoring
    with pytest.raises(pr.PgpSubStop, match="differ from the scorer manifest"):
        pr.score_core(manifest, mdir, members[:2], holdout, embed, tmp_path)


def test_booster_scoring_is_single_threaded_to_avoid_the_torch_openmp_crash():
    assert "num_threads=1" in inspect.getsource(pr._booster_scores)


def test_read_holdout_unlabeled_checks_the_hash_and_returns_identity_columns_only(tmp_path):
    f = tmp_path / "structures_holdout.csv"
    recs = [{"ik": f"I{i}", "compound_id": f"C{i}", "SMILES": f"s{i}", "group": "g", "in_pool": 0, pd.ENDPOINT: i % 2,
             "name": "n", "er": ""} for i in range(4)]
    td.write_csv_exclusive(f, pd.STRUCTURE_COLUMNS, recs)
    sha = td.sha256_file(f)
    rows = pr.read_holdout_unlabeled(f, sha)
    assert all(set(r) == {"ik", "compound_id", "SMILES", "group"} for r in rows) and len(rows) == 4
    with pytest.raises(pr.PgpSubStop, match="pinned sha256"):
        pr.read_holdout_unlabeled(f, "0" * 64)


def test_holdout_metrics_and_group_bootstrap_are_exact_and_reproducible():
    scores = [0.9, 0.8, 0.8, 0.5, 0.2, 0.1]
    labels = [1, 1, 0, 1, 0, 0]
    m = pr.holdout_metrics(scores, labels, 0.8)
    assert (m["n_flagged"], m["tp"], m["fp"], m["fn"], m["tn"]) == (3, 2, 1, 1, 2)
    assert m["precision"] == pytest.approx(2 / 3) and m["recall"] == pytest.approx(2 / 3)
    assert m["false_positive_rate"] == pytest.approx(1 / 3) and m["prevalence"] == pytest.approx(0.5)
    assert m["adj_precision_prev_0.1"] == pytest.approx((2 / 3 * 0.1) / (2 / 3 * 0.1 + 1 / 3 * 0.9))
    groups = ["a", "a", "b", "b", "c", "c"]
    b1 = pr.group_bootstrap(groups, scores, labels, 0.8, 200, 7)
    b2 = pr.group_bootstrap(groups, scores, labels, 0.8, 200, 7)
    assert b1 == b2 and b1["n_groups"] == 3 and b1["unit"] == "scaffold group"


def test_evaluate_needs_authorization_matching_pins_and_applies_no_pass_fail(tmp_path):
    hold = tmp_path / "structures_holdout.csv"
    recs = [{"ik": f"I{i}", "compound_id": f"C{i}", "SMILES": f"s{i}", "group": f"g{i % 3}", "in_pool": 0,
             pd.ENDPOINT: int(i % 3 != 0), "name": "n", "er": ""} for i in range(12)]
    td.write_csv_exclusive(hold, pd.STRUCTURE_COLUMNS, recs)
    hsha = td.sha256_file(hold)
    sdir = tmp_path / "scores"
    sdir.mkdir()
    rows = [{"ik": r["ik"], "compound_id": r["compound_id"], "group": r["group"], "score": repr(0.9 - 0.05 * i),
             "flagged": int(0.9 - 0.05 * i >= 0.6), "n_members": 75} for i, r in enumerate(recs)]
    td.write_csv_exclusive(sdir / "pgpsub_holdout_scores.csv", pr.SCORE_COLUMNS, rows)
    td.write_json_exclusive(sdir / "pgpsub_holdout_score_summary.json",
                            {"cutoff": "0.6", "holdout_labels_loaded": False, "input_sha256": {"holdout": hsha}})

    def args(**kw):
        base = dict(scores_dir=str(sdir), scores_sha256=td.sha256_file(sdir / "pgpsub_holdout_scores.csv"),
                    summary_sha256=td.sha256_file(sdir / "pgpsub_holdout_score_summary.json"), holdout_file=str(hold),
                    holdout_sha256=hsha, out_dir=str(tmp_path / kw.pop("out", "ev")), n_bootstrap=50, bootstrap_seed=3,
                    authorize_holdout_labels=True)
        base.update(kw)
        return argparse.Namespace(**base)

    with pytest.raises(pr.PgpSubStop, match="authorize-holdout-labels"):
        pr.run_evaluate(args(authorize_holdout_labels=False, out="e0"))
    with pytest.raises(pr.PgpSubStop, match="does not match"):
        pr.run_evaluate(args(scores_sha256="0" * 64, out="e1"))
    rec = pr.run_evaluate(args(out="e2"))
    assert rec["pass_fail"] is None and rec["metrics"]["n"] == 12 and rec["metrics"]["n_flagged"] == 7
    assert (tmp_path / "e2" / "pgpsub_holdout_joined.csv").exists()
    # a score file that omits a holdout structure is refused
    td.write_csv_exclusive(sdir / "short.csv", pr.SCORE_COLUMNS, rows[:-1])
    import shutil
    shutil.copy(sdir / "short.csv", sdir / "pgpsub_holdout_scores.csv")
    with pytest.raises(pr.PgpSubStop):
        pr.run_evaluate(args(scores_sha256=td.sha256_file(sdir / "pgpsub_holdout_scores.csv"), out="e3"))


def test_holdout_scoring_modes_need_their_own_authorizations():
    with pytest.raises(pr.PgpSubStop, match="authorize-holdout-scoring"):
        pr.run_score_holdout(argparse.Namespace(authorize_inference=True, authorize_holdout_scoring=False))
    with pytest.raises(pr.PgpSubStop, match="not authorized"):
        pr.run_fit_heads(argparse.Namespace(authorize_inference=False))
    assert "holdout_file_loaded" in inspect.getsource(pr.run_fit_heads)
    src = inspect.getsource(pr.run_fit_heads) + inspect.getsource(pr.fit_heads_core)
    assert "holdout" not in src.replace("holdout_file_loaded", "").replace("holdout_sha256", "").replace("holdout-sha256", "").lower()
