"""Tests for the P-gp substrate-negative supplement (pgp_supp, D057). No encoder, no checkpoints, no RDKit."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pgp_supp as ps  # noqa: E402

TABLE = {  # smiles -> (full key, connectivity block, scaffold)
    "dup1": ("AAAAAAAAAAAAAA-S1", "AAAAAAAAAAAAAA", "sc1"),
    "dup2": ("AAAAAAAAAAAAAA-S1", "AAAAAAAAAAAAAA", "sc1"),
    "new": ("BBBBBBBBBBBBBB-S1", "BBBBBBBBBBBBBB", "sc2"),
    "newtest": ("CCCCCCCCCCCCCC-S1", "CCCCCCCCCCCCCC", "sc3"),
    "inhib": ("DDDDDDDDDDDDDD-S1", "DDDDDDDDDDDDDD", "sc4"),
    "neg": ("EEEEEEEEEEEEEE-S1", "EEEEEEEEEEEEEE", "sc5"),
    "intest": ("FFFFFFFFFFFFFF-S1", "FFFFFFFFFFFFFF", "sc6"),
    "acyc": ("GGGGGGGGGGGGGG-S1", "GGGGGGGGGGGGGG", ""),
}


def info_fn(smiles):
    if smiles not in TABLE:
        return None
    ik, ik14, scaffold = TABLE[smiles]
    return {"ik": ik, "ik14": ik14, "scaffold": scaffold}


COMPOUNDS = {
    "DDDDDDDDDDDDDD": {"group": "sc4", "part": "dev", "in_pool": 0, "n_structures": 1},
    "EEEEEEEEEEEEEE": {"group": "sc5", "part": "dev", "in_pool": 0, "n_structures": 1},
    "FFFFFFFFFFFFFF": {"group": "sc6", "part": "test", "in_pool": 0, "n_structures": 1},
    "XXXXXXXXXXXXXX": {"group": "sc3", "part": "test", "in_pool": 0, "n_structures": 1},
}
DEV = [{"compound_id": "DDDDDDDDDDDDDD", "labels": {"PGP": 1}}, {"compound_id": "EEEEEEEEEEEEEE", "labels": {"PGP": 0}}]


def rows(*names):
    return [{"name": n, "smiles": n} for n in names]


def test_dispositions_cover_every_case():
    got = {r["name"]: r["disposition"] for r in ps.classify(
        rows("new", "dup1", "dup2", "inhib", "neg", "intest", "newtest", "acyc", "bad"), COMPOUNDS, DEV, info_fn)}
    assert got == {"new": ps.ADDED, "dup1": ps.ADDED, "dup2": ps.DUPLICATE, "inhib": ps.CONFLICT,
                   "neg": ps.ALREADY_NEG, "intest": ps.IN_TEST, "newtest": ps.TEST_GROUP,
                   "acyc": ps.ADDED, "bad": ps.UNPARSEABLE}


def test_acyclic_group_follows_the_connectivity_block():
    rec = [r for r in ps.classify(rows("acyc"), COMPOUNDS, DEV, info_fn)][0]
    assert rec["group"] == "acyclic:GGGGGGGGGGGGGG"


def test_supplement_labels_must_all_be_substrate_negative(tmp_path):
    good = tmp_path / "g.csv"
    good.write_text("drug_name,smiles,label\na,C,substrate_negative\n")
    assert ps.read_supplement(good) == [{"name": "a", "smiles": "C"}]
    for i, bad in enumerate(("drug_name,smiles,label\na,C,inhibitor\n", "drug_name,smiles\na,C\n",
                             "drug_name,smiles,label\n,C,substrate_negative\n")):
        path = tmp_path / f"b{i}.csv"
        path.write_text(bad)
        with pytest.raises(ps.SuppError):
            ps.read_supplement(path)


def test_new_compounds_keep_whole_groups_and_existing_assignments():
    assignment = {"a": 1, "b": 2, "c": 3}
    groups = {"a": "g1", "b": "g2", "c": "g3"}
    new = {"n1": "g2", "n2": "g9", "n3": "g9"}
    out = ps.assign_new_folds(new, assignment, groups, seed=7)
    assert out["n1"] == 2  # joins the existing group's fold
    assert out["n2"] == out["n3"]  # a new group stays whole
    assert set(out) == set(new)
    assert out == ps.assign_new_folds(new, assignment, groups, seed=7)  # deterministic


def test_panel_input_removes_only_added_supplement_drugs(tmp_path):
    report = tmp_path / "r.json"
    report.write_text(json.dumps({"dispositions": [
        {"name": "digoxin", "ik14": "BBBBBBBBBBBBBB", "disposition": ps.ADDED},
        {"name": "loperamide", "ik14": "DDDDDDDDDDDDDD", "disposition": ps.CONFLICT}]}))
    panel = tmp_path / "p.csv"
    panel.write_text("name,smiles\nDigoxin,new\nlosartan,neg\nloperamide,inhib\n")
    import tdi_data as td

    args = type("A", (), {"report": str(report), "report_sha256": td.sha256_file(report),
                          "panel_csv": str(panel), "out_csv": str(tmp_path / "o.csv")})()
    out = ps.run_panel_input(args, info_fn)
    assert out["kept"] == ["losartan", "loperamide"]
    assert out["removed"] == [{"panel_name": "Digoxin", "supplement_name": "digoxin"}]


def test_script_never_opens_the_sealed_test_table_for_reading_labels():
    src = Path(ps.__file__).read_text()
    assert "read_structures(split_dir / \"structures_test.csv\")" not in src
    assert "copyfile(split_dir / \"structures_test.csv\"" in src
