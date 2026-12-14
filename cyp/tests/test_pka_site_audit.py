"""Tests for the pKa site-audit logic: pure RDKit logic on small molecules (no model, no network)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pka_site_audit as au  # noqa: E402

Chem = pytest.importorskip("rdkit.Chem")


def group(smiles, atom_symbol_idx, kind):
    mol = Chem.MolFromSmiles(smiles)
    return au.classify_group(mol, atom_symbol_idx, kind)


@pytest.mark.parametrize("smi,idx,kind,expected", [
    ("CC(=O)O", 3, "acid", "carboxylic acid"),
    ("Oc1ccccc1", 0, "acid", "phenol OH"),
    ("NS(=O)(=O)c1ccccc1", 0, "acid", "sulfonamide NH"),
    ("CC(=O)NC", 3, "acid", "amide, urea or carbamate NH"),
    ("c1c[nH]cn1", 2, "acid", "azole NH (non-tetrazole)"),
    ("c1nnn[nH]1", 4, "acid", "tetrazole NH"),
    ("CCO", 2, "acid", "aliphatic alcohol OH"),
    ("CC[NH3+]", 2, "base", "aliphatic amine"),
    ("c1cc[nH+]cc1", 3, "base", "pyridine-type N"),
    ("c1c[nH+]c[nH]1", 2, "base", "azole N (imidazole-type)"),
    ("NC(=[NH2+])c1ccccc1", 2, "base", "amidine or guanidine"),
    ("CC(=O)[NH2+]C", 3, "base", "amide N"),
    ("c1ccccc1[NH3+]", 6, "base", "anilinic or heteroaryl-amine N"),
    ("Cc1ccnc(N)n1", 6, "acid", "aryl amine NH"),                 # 2-aminopyrimidine NH is not an amidine
    ("Cc1ccnc([NH3+])n1", 6, "base", "anilinic or heteroaryl-amine N"),
])
def test_group_labels(smi, idx, kind, expected):
    assert group(smi, idx, kind) == expected


def test_status_uses_group_windows_and_flags_doubtful_groups_without_substitution():
    assert au.status_of("acid", "carboxylic acid", 4.0) == "supported"
    assert au.status_of("acid", "carboxylic acid", 9.0) == "doubtful_value"
    assert au.status_of("acid", "amide, urea or carbamate NH", 9.5) == "doubtful_group"
    assert au.status_of("base", "aliphatic amine", 9.5) == "supported"
    assert au.status_of("base", "made up group", 5.0) == "unclassified"


def site(kind, pka, prot_mapped, deprot_mapped, center, **kw):
    return {"kind": kind, "pka": pka, "pka_stddev": 0.3, "center": center,
            "pair": {"protonated_mapped": prot_mapped, "deprotonated_mapped": deprot_mapped, "center": center,
                     "center_symbol": "O", "protonated_smiles": "", "deprotonated_smiles": "", **kw}}


def mapped(smi):
    m = Chem.MolFromSmiles(smi)
    for a in m.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    return Chem.MolToSmiles(m)


def test_pair_check_accepts_a_clean_acid_and_rejects_wrong_label_or_extra_change():
    ok = site("acid", 4.2, mapped("CC(=O)O"), mapped("CC(=O)[O-]"), 3)
    assert au.pair_check(ok) == {"ok": True, "problems": []}
    wrong_label = dict(ok, kind="base")
    assert not au.pair_check(wrong_label)["ok"]
    extra = site("acid", 4.2, mapped("CC(=O)O"), mapped("OC(=O)[O-]"), 3)      # a second atom changed
    assert not au.pair_check(extra)["ok"]
    no_change = site("acid", 4.2, mapped("CC(=O)O"), mapped("CC(=O)O"), 3)
    assert not au.pair_check(no_change)["ok"]


def test_pair_check_accepts_a_clean_base():
    b = site("base", 9.5, mapped("CC[NH3+]"), mapped("CCN"), 2)
    assert au.pair_check(b)["ok"]


def test_select_sites_is_lowest_acid_and_highest_base_and_none_when_absent():
    sites = [{"kind": "acid", "pka": 9.0}, {"kind": "acid", "pka": 4.0}, {"kind": "base", "pka": 5.0},
             {"kind": "base", "pka": 8.5}]
    sel = au.select_sites(sites)
    assert sel["acid"]["pka"] == 4.0 and sel["base"]["pka"] == 8.5
    only_base = au.select_sites([{"kind": "base", "pka": 6.0}])
    assert only_base["acid"] is None and only_base["base"]["pka"] == 6.0
    assert au.select_sites([]) == {"acid": None, "base": None}


def test_input_group_flags():
    assert au.input_group_flags("CC(=O)O")["has_carboxylic_acid"] is True
    assert au.input_group_flags("CCN(C)C")["has_aliphatic_amine"] is True
    f = au.input_group_flags("CC(=O)Nc1ccccc1")
    assert f == {"has_carboxylic_acid": False, "has_aliphatic_amine": False}


def test_no_sealed_references_and_no_model_import():
    text = (SCRIPTS / "pka_site_audit.py").read_text()
    for banned in ("structures_test", "compounds.csv", "import torch", "pkasolver"):
        assert banned not in text.replace("pkasolver-lite", "")
