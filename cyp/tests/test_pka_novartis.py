"""Tests for the Novartis pKa scoring harness: pure logic only (no model, no network)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pka_novartis as pn  # noqa: E402
from pka_smoke import SmokeStop  # noqa: E402

Chem = pytest.importorskip("rdkit.Chem")


def test_error_metrics_known_values():
    m = pn.error_metrics([1.0, 3.0, 5.0], [2.0, 3.0, 3.0])     # errors -1, 0, +2
    assert m["n"] == 3 and m["mae"] == pytest.approx(1.0) and m["rmse"] == pytest.approx((5 / 3) ** 0.5)
    assert m["bias"] == pytest.approx(1 / 3) and m["within_1"] == pytest.approx(2 / 3) and m["max_abs_error"] == 2.0


def test_error_metrics_refuses_empty_or_unequal_lists():
    with pytest.raises(SmokeStop):
        pn.error_metrics([], [])
    with pytest.raises(SmokeStop):
        pn.error_metrics([1.0], [1.0, 2.0])


def test_perfect_prediction_has_r2_one_and_constant_target_has_no_r2():
    assert pn.error_metrics([1.0, 2.0, 4.0], [1.0, 2.0, 4.0])["r2"] == pytest.approx(1.0)
    assert pn.error_metrics([1.0, 2.0], [3.0, 3.0])["r2"] is None


def test_constant_baseline_is_mae_around_the_mean():
    assert pn.constant_baseline_mae([1.0, 3.0]) == pytest.approx(1.0)


def test_by_group_splits_on_the_key():
    rows = [{"site_type": "acidic", "pred": 4.0, "true": 5.0}, {"site_type": "basic", "pred": 9.0, "true": 9.0},
            {"site_type": "acidic", "pred": 4.0, "true": 3.0}]
    g = pn.by_group(rows, "site_type")
    assert g["acidic"]["n"] == 2 and g["acidic"]["mae"] == pytest.approx(1.0) and g["basic"]["mae"] == 0.0


def test_verdict_is_a_simple_threshold_with_no_default_tolerance():
    assert pn.verdict(0.86, 1.0) == "PASS" and pn.verdict(1.01, 1.0) == "FAIL" and pn.verdict(1.0, 1.0) == "PASS"
    with pytest.raises(SystemExit):                                  # --max-mae is required, no default
        pn.main(["--source-dir", "x", "--archive", "y", "--out-dir", "z"])


def test_count_outcomes_keeps_unscored_classes_visible():
    recs = [{"outcome": "scored"}, {"outcome": "no_pair"}, {"outcome": "scored"}, {"outcome": "predict_failure"}]
    assert pn.count_outcomes(recs) == {"scored": 2, "no_pair": 1, "predict_failure": 1}


def test_same_reaction_centre_charge_detects_unusable_pairs():
    prot, deprot = Chem.MolFromSmiles("C[NH3+]"), Chem.MolFromSmiles("CN")
    assert pn.same_reaction_centre_charge(prot, deprot, 1) is False
    assert pn.same_reaction_centre_charge(prot, prot, 1) is True


def test_overlap_count_and_canonical_form_ignores_stereo():
    a = pn.canonical_no_stereo(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    b = pn.canonical_no_stereo(Chem.MolFromSmiles("C[C@@H](N)C(=O)O"))
    assert a == b
    assert pn.overlap_count([a, "CCO"], [b, "CCC"]) == {"n_test": 2, "n_in_training": 1, "n_train_unique": 2}


def test_recorded_constants_and_no_sealed_references():
    assert pn.NOVARTIS_N == 280 and len(pn.NOVARTIS_SHA256) == 64 and len(pn.TRAIN_SHA256) == 64
    text = (SCRIPTS / "pka_novartis.py").read_text()
    for banned in ("structures_test", "compounds.csv"):
        assert banned not in text


def test_rows_csv_round_trip(tmp_path):
    rec = {"row": 0, "smiles": "CCO", "site_type": "basic", "marvin_atom": 1, "true": 9.0, "marvin_pka": 9.5,
           "pred": 8.5, "ensemble_sd": 0.2, "outcome": "scored", "reason": ""}
    p = tmp_path / "r.csv"
    pn.write_rows_csv([rec], p)
    assert p.read_text().splitlines()[1].startswith("0,CCO,basic,1,9.0,9.5,8.5,0.2,scored")
