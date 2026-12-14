"""Tests for the pKa coverage harness: pure logic only (no model, no network)."""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pka_coverage as pc  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DEV_CSV = REPO / "analysis" / "cyp_016_ppb_split_20261213" / "structures_dev.csv"


def test_band_of_uses_the_d059_edges_and_splits_the_top_band_by_ceiling():
    assert pc.band_of(89.99, 0) == "<90" and pc.band_of(90.0, 0) == "90-<99" and pc.band_of(98.99, 0) == "90-<99"
    assert pc.band_of(99.0, 0) == "99-<99.9" and pc.band_of(99.89, 0) == "99-<99.9"
    assert pc.band_of(99.9, 0) == ">=99.9 below ceiling" and pc.band_of(99.95, 1) == ">=99.9 at ceiling"


def test_evenly_spaced_is_deterministic_in_range_and_unique():
    a = pc.evenly_spaced(1288, 5)
    assert a == pc.evenly_spaced(1288, 5) and len(a) == 5 and a[0] == 0 and a[-1] < 1288
    assert pc.evenly_spaced(10, 0) == list(range(10)) and pc.evenly_spaced(10, 99) == list(range(10))


def test_count_by_band_and_failures_stay_separate_from_no_site():
    recs = [{"band": "<90", "outcome": "sites"}, {"band": "<90", "outcome": "no_site"},
            {"band": "<90", "outcome": "failure"}, {"band": ">=99.9 at ceiling", "outcome": "timeout"}]
    c = pc.count_by_band(recs)
    assert c["<90"] == {"n": 3, "sites": 1, "no_site": 1, "failure": 1, "timeout": 0}
    assert c[">=99.9 at ceiling"]["timeout"] == 1 and c["90-<99"]["n"] == 0


def test_site_count_table_ignores_failures_and_timeouts():
    mk = lambda o, n: {"outcome": o, "sites": [{}] * n}
    assert pc.site_count_table([mk("no_site", 0), mk("sites", 1), mk("sites", 2), mk("sites", 5),
                                mk("failure", 0), mk("timeout", 0)]) == {"0": 1, "1": 1, "2": 1, "3+": 1}


def test_charge_summary_and_empty_case():
    s = pc.charge_summary([-1.0, 0.0, 0.0, 1.0])
    assert s["n"] == 4 and s["min"] == -1.0 and s["max"] == 1.0 and s["median"] == 0.0 and s["n_abs_gt_0.5"] == 2
    assert pc.charge_summary([]) == {"n": 0}


def test_timing_extrapolation_divides_by_workers_and_handles_no_data():
    t = pc.timing_extrapolation([1.0, 3.0], 100, 2)
    assert t["mean_s"] == 2.0 and t["extrapolated_total_s_mean"] == 100.0 and t["extrapolated_total_s_if_all_were_max"] == 150.0
    assert pc.timing_extrapolation([], 100, 2) == {"n_measured": 0}


def test_flags_from_smiles_and_sites():
    pytest.importorskip("rdkit")
    sites = [{"pka": 4.0}, {"pka": 9.0}, {"pka": 14.0}]
    f = pc.structure_flags("C[NH3+].[Cl-]", sites)
    assert f == {"multi_fragment": True, "charged_input": True, "polyprotic": True, "site_out_of_range": True}
    f = pc.structure_flags("CCO", [{"pka": 9.0}])
    assert f == {"multi_fragment": False, "charged_input": False, "polyprotic": False, "site_out_of_range": False}


def test_read_inputs_joins_bands_and_refuses_mismatches(tmp_path):
    meta = tmp_path / "s.csv"
    meta.write_text("ik,PB,ceiling\nAAA,50.0,0\nBBB,99.95,1\n")
    tsv = tmp_path / "d.tsv"
    tsv.write_text("AAA\tCCO\nBBB\tCCC\n")
    rows = pc.read_inputs(tsv, meta)
    assert [r["band"] for r in rows] == ["<90", ">=99.9 at ceiling"]
    tsv.write_text("AAA\tCCO\nZZZ\tCCC\n")
    with pytest.raises(pc.CoverageStop):
        pc.read_inputs(tsv, meta)
    tsv.write_text("AAA\tCCO\n")
    with pytest.raises(pc.CoverageStop):
        pc.read_inputs(tsv, meta)


def test_timeout_is_not_swallowed_by_except_exception():
    assert issubclass(pc.StructureTimeout, BaseException) and not issubclass(pc.StructureTimeout, Exception)


@pytest.mark.skipif(not DEV_CSV.exists(), reason="frozen development structures not present")
def test_dev_band_counts_match_the_recorded_split():
    import csv

    with open(DEV_CSV, newline="") as fh:
        rows = list(csv.DictReader(fh))
    c = Counter(pc.band_of(float(r["PB"]), int(r["ceiling"])) for r in rows)
    assert c == {"<90": 414, "90-<99": 634, "99-<99.9": 214, ">=99.9 below ceiling": 22, ">=99.9 at ceiling": 4}
    assert pc.file_sha256(DEV_CSV) == pc.STRUCTURES_DEV_SHA256


def test_no_sealed_references_and_smoke_gate_runs_before_structures():
    text = (SCRIPTS / "pka_coverage.py").read_text()
    for banned in ("structures_test", "compounds.csv"):
        assert banned not in text
    assert text.index("SMOKE GATE: FAIL") < text.index("ProcessPoolExecutor(max_workers")


def test_pair_record_keeps_pair_centre_and_frame_check():
    Chem = pytest.importorskip("rdkit.Chem")
    prot, deprot = Chem.MolFromSmiles("CC(=O)O"), Chem.MolFromSmiles("CC(=O)[O-]")
    r = pc.pair_record(prot, deprot, 3, Chem.MolFromSmiles("CC(=O)O"))
    assert r["center"] == 3 and r["center_symbol"] == "O" and r["center_charge_prot"] == 0 and r["center_charge_deprot"] == -1
    assert r["center_hs_prot"] == 1 and r["center_hs_deprot"] == 0 and r["frame_matches_input_elements"] is True
    assert ":4]" in r["protonated_mapped"] and r["protonated_smiles"] == "CC(=O)O"
    assert pc.pair_record(prot, deprot, 3, Chem.MolFromSmiles("OC(=O)C"))["frame_matches_input_elements"] is False
    assert "frame_matches_input_elements" not in pc.pair_record(prot, deprot, 3)
