"""Tests for the cpLogD benchmark module (pure parts, RDKit-based key handling, tiny gzip scans, loader checks)."""
from __future__ import annotations

import csv
import gzip
import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import cplogd_bench as cb  # noqa: E402
import ppb_data as pd  # noqa: E402
import tdi_data as td  # noqa: E402

EDGES = [90.0, 99.0, 99.9]
rdkit = pytest.importorskip("rdkit")


def write_dev(path, rows):
    cols = ["ik", "compound_id", "SMILES", "group", "in_pool", "PB", "ceiling", "PPB", "name"]
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def dev_row(ik, smiles, pb, ceiling=0, name="n"):
    return {"ik": ik, "compound_id": ik[:14], "SMILES": smiles, "group": "g", "in_pool": 0, "PB": repr(pb),
            "ceiling": ceiling, "PPB": repr(pd.log10_fu(pb)), "name": name}


def real_dev_rows():
    from rdkit import Chem

    out = []
    for smi, pb, ceil in (("CCO", 50.0, 0), ("CC(=O)O", 95.0, 0), ("c1ccccc1", 99.5, 0), ("CCCCCC", 99.95, 1)):
        out.append(dev_row(Chem.MolToInchiKey(Chem.MolFromSmiles(smi)), smi, pb, ceil))
    return out


def test_verify_sums_checks_every_file(tmp_path):
    (tmp_path / "a.txt").write_text("x")
    (tmp_path / "SHA256SUMS").write_text(f"{td.sha256_file(tmp_path / 'a.txt')}  a.txt\n")
    assert cb.verify_sums(tmp_path) == {"a.txt": td.sha256_file(tmp_path / "a.txt")}
    (tmp_path / "a.txt").write_text("y")
    with pytest.raises(cb.BenchStop):
        cb.verify_sums(tmp_path)


def test_collapse_uses_median_and_flags_conflict_and_assay_limits():
    recs = [{"ik14": "A", "value": 1.0}, {"ik14": "A", "value": 1.2}, {"ik14": "A", "value": 3.0},
            {"ik14": "B", "value": -1.5}, {"ik14": "C", "value": 4.5}, {"ik14": "D", "value": 2.0}]
    c = cb.collapse_by_block(recs)
    assert c["A"]["median"] == 1.2 and c["A"]["n"] == 3 and c["A"]["spread"] == pytest.approx(2.0) and c["A"]["conflict"]
    assert c["B"]["at_limit"] and c["C"]["at_limit"] and not c["D"]["at_limit"] and not c["D"]["conflict"]


def test_parse_prediction_keeps_every_failure_with_a_reason():
    ok = cb.parse_prediction(200, '{"predictionMidpoint":-0.31,"lower":-0.579,"upper":-0.042}')
    assert ok["ok"] and ok["mid"] == -0.31 and ok["lower"] == -0.579 and ok["upper"] == -0.042
    for http, body in ((400, '{"code":400}'), (200, "not json"), (200, "{}"), (200, '{"predictionMidpoint":"x"}'),
                       (200, '{"predictionMidpoint":true}'), (200, '{"predictionMidpoint":NaN}'), (200, "[1]")):
        r = cb.parse_prediction(http, body)
        assert r["ok"] is False and r["reason"]


def test_read_predictions_requires_exactly_the_dev_structures_once(tmp_path):
    f = tmp_path / "p.tsv"
    f.write_text('a\t200\t{"predictionMidpoint":1.0}\nb\t400\t{"code":400}\n')
    out = cb.read_predictions(f, ["a", "b"])
    assert out["a"]["ok"] and not out["b"]["ok"]
    with pytest.raises(cb.BenchStop):
        cb.read_predictions(f, ["a", "b", "c"])
    f.write_text('a\t200\t{"predictionMidpoint":1.0}\na\t200\t{"predictionMidpoint":2.0}\n')
    with pytest.raises(cb.BenchStop):
        cb.read_predictions(f, ["a"])
    f.write_text("a\t200\n")
    with pytest.raises(cb.BenchStop):
        cb.read_predictions(f, ["a"])


def test_mol_keys_whole_and_parent_and_unparseable():
    k = cb.mol_keys("CC(=O)[O-].[Na+]")
    acetate = cb.mol_keys("CC(=O)[O-]")
    assert k["multi"] and k["parent_ik"] == acetate["ik"] and k["ik"] != acetate["ik"]
    assert not cb.mol_keys("CCO")["multi"]
    assert cb.mol_keys("not a smiles") is None


def make_extract(path, smiles_list, column="canonical_smiles"):
    with gzip.open(path, "wt", newline="") as h:
        h.write(f"{column}\tcx_logd\n")
        for s in smiles_list:
            h.write(f"{s}\t1.0\n")


def test_scan_extract_finds_exact_block_and_parent_matches_and_counts_unparsed(tmp_path):
    dev = [cb.mol_keys(s) for s in ("CCO", "C[C@H](O)C(=O)O", "c1ccccc1")]
    f = tmp_path / "t.csv.gz"
    # ethanol exact; lactic acid only as the other enantiomer (block only); benzene only as a sodium-free salt form absent
    make_extract(f, ["CCO", "C[C@@H](O)C(=O)O", "garbage", "CCCC", "c1ccccc1.[Cl-]"])
    r = cb.scan_extract(f, "canonical_smiles", dev)
    found = r["found"]
    assert r["n_rows"] == 5 and r["n_unparsed"] == 1
    assert dev[0]["ik"] in found["full"]
    assert dev[1]["ik"] not in found["full"] and dev[1]["ik"][:14] in found["block"]
    assert dev[2]["ik"] not in found["full"] and dev[2]["parent_ik"] in found["parent_full"]
    assert cb.classify(dev[0], found) == "exact_in_training"
    assert cb.classify(dev[1], found) == "unknown_block_only"
    assert cb.classify(dev[2], found) == "unknown_parent_only"
    assert cb.classify(cb.mol_keys("CCCCCCCC"), found) == "non_overlap_confirmed"
    with pytest.raises(cb.BenchStop):
        cb.scan_extract(f, "no_such_column", dev)


def structures(n_pb):
    return [{"ik": f"IK{i:012d}-AAAAAAAAAA-N", "compound_id": f"IK{i:012d}", "name": f"s{i}", "pb": pb, "ceiling": c,
             "labels": {pd.ENDPOINT: pd.log10_fu(pb)}} for i, (pb, c) in enumerate(n_pb)]


def test_groups_split_the_top_band_by_ceiling():
    dev = structures([(50, 0), (95, 0), (99.5, 0), (99.92, 0), (99.95, 1)])
    assert [cb.group_of(s, EDGES) for s in dev] == ["<90", "90-<99", "99-<99.9", ">=99.9 below ceiling", ">=99.9 at ceiling"]


def test_coverage_table_counts_failures_by_group():
    dev = structures([(50, 0), (50, 0), (99.92, 0), (99.95, 1)])
    ok = {"ok": True, "mid": 0.0, "lower": None, "upper": None, "reason": ""}
    bad = {"ok": False, "mid": None, "lower": None, "upper": None, "reason": "http 400"}
    preds = {dev[0]["ik"]: ok, dev[1]["ik"]: bad, dev[2]["ik"]: bad, dev[3]["ik"]: ok}
    t = {r["group"]: r for r in cb.coverage_table(dev, preds, EDGES)}
    assert t["<90"]["n"] == 2 and t["<90"]["n_predicted"] == 1 and t["<90"]["failures"] == {"http 400": 1}
    assert t[">=99.9 below ceiling"]["n_predicted"] == 0 and t[">=99.9 at ceiling"]["n_predicted"] == 1


def test_matched_rows_summary_and_misses_use_prediction_minus_measured():
    dev = structures([(50, 0), (95, 0), (99.92, 0)])
    preds = {s["ik"]: {"ok": True, "mid": m, "lower": m - 0.5, "upper": m + 0.5, "reason": ""}
             for s, m in zip(dev, (1.0, 2.0, 1.0))}
    az = {dev[0]["compound_id"]: {"median": 0.5, "n": 1, "spread": 0.0, "conflict": False, "at_limit": False},
          dev[1]["compound_id"]: {"median": 3.0, "n": 2, "spread": 0.9, "conflict": True, "at_limit": False},
          dev[2]["compound_id"]: {"median": 4.5, "n": 1, "spread": 0.0, "conflict": False, "at_limit": True}}
    overlap = {s["ik"]: {"class_training": "exact_in_training", "in_validation_exact": 0} for s in dev}
    rows = cb.matched_rows(dev, preds, az, overlap, EDGES)
    assert [round(r["error"], 6) for r in rows] == [0.5, -1.0, -3.5]
    s = cb.summarize_matched(rows)
    assert s["all"]["n"] == 3 and s["all"]["bias"] == pytest.approx((0.5 - 1.0 - 3.5) / 3)
    assert s["without_conflict_blocks"]["n"] == 2 and s["without_values_at_assay_limits"]["n"] == 2
    assert s["without_both"]["n"] == 1 and s["by_overlap_class"]["exact_in_training"]["n"] == 3
    assert [r["ik"] for r in cb.largest_misses(rows, 2)] == [dev[2]["ik"], dev[1]["ik"]]
    assert sorted(s["by_group"]) == [">=99.9 below ceiling", "90-<99", "<90"] or len(s["by_group"]) == 3


def test_prepare_writes_only_dev_ik_and_smiles_and_checks_the_hash(tmp_path):
    d = tmp_path / "split"
    d.mkdir()
    write_dev(d / "structures_dev.csv", real_dev_rows())
    sha = td.sha256_file(d / "structures_dev.csv")

    class A:
        ppb_split_dir, structures_dev_sha256, out_dir = str(d), sha, str(tmp_path / "out")

    m = cb.prepare(A())
    lines = (tmp_path / "out" / "dev_input.tsv").read_text().splitlines()
    assert m["n_structures"] == 4 and len(lines) == 4 and all(len(l.split("\t")) == 2 for l in lines)
    assert m["labels_included"] is False and m["sealed_test_file_read"] is False
    A.out_dir = str(tmp_path / "out2")
    A.structures_dev_sha256 = "0" * 64
    with pytest.raises(cb.BenchStop):
        cb.prepare(A())


def test_prepare_refuses_a_smiles_with_a_tab(tmp_path):
    d = tmp_path / "split"
    d.mkdir()
    rows = real_dev_rows()
    rows[0]["SMILES"] = "CC\tO"
    write_dev(d / "structures_dev.csv", rows)

    class A:
        ppb_split_dir, out_dir = str(d), str(tmp_path / "o")
        structures_dev_sha256 = td.sha256_file(d / "structures_dev.csv")

    with pytest.raises(cb.BenchStop):
        cb.prepare(A())


def test_no_sealed_test_file_is_referenced():
    src = inspect.getsource(cb)
    for banned in ("structures_test", "structures-test", "compounds.csv", "authorize-test-scoring"):
        assert banned not in src
