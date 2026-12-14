"""Tests for the C versus C plus logD comparison: pure logic only (no model, no network, no sealed file)."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import ppb_logd as pl  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REAL = REPO / "analysis" / "cyp_016_cplogd_infer_3612379" / "predictions.tsv"
REAL_SHA = "608171fc04a60e8aa039c3e98ec4c70ab2ca0685e364b4d36b9e0f873b7fbc29"


def write_tsv(path, rows):
    path.write_text("".join(f"{ik}\t{http}\t{body}\n" for ik, http, body in rows))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def body(v):
    return json.dumps({"smiles": "C", "predictionMidpoint": v})


def test_read_logd_parses_and_keeps_every_structure(tmp_path):
    p = tmp_path / "p.tsv"
    sha = write_tsv(p, [("A", "200", body(1.5)), ("B", "200", body(-0.25))])
    assert pl.read_logd(p, sha, ["A", "B"]) == {"A": 1.5, "B": -0.25}


@pytest.mark.parametrize("rows,why", [
    ([("A", "200", body(1.0)), ("B", "500", body(1.0))], "HTTP"),
    ([("A", "200", body(1.0)), ("A", "200", body(2.0)), ("B", "200", body(1.0))], "Duplicate"),
    ([("A", "200", body(1.0))], "covers"),                                           # B missing
    ([("A", "200", body(1.0)), ("B", "200", body(1.0)), ("C", "200", body(1.0))], "covers"),   # extra C
    ([("A", "200", body(1.0)), ("B", "200", "{}")], "predictionMidpoint"),
    ([("A", "200", body(1.0)), ("B", "200", '{"predictionMidpoint": NaN}')], "finite"),
    ([("A", "200", body(1.0)), ("B", "200", "not json")], "predictionMidpoint"),
])
def test_read_logd_stops_on_any_bad_record_and_never_imputes(tmp_path, rows, why):
    p = tmp_path / "p.tsv"
    sha = write_tsv(p, rows)
    with pytest.raises(pl.LStop, match=why):
        pl.read_logd(p, sha, ["A", "B"])


def test_read_logd_stops_on_hash_mismatch(tmp_path):
    p = tmp_path / "p.tsv"
    write_tsv(p, [("A", "200", body(1.0))])
    with pytest.raises(Exception):
        pl.read_logd(p, "0" * 64, ["A"])


def test_logd_column_follows_structure_order_not_file_order():
    structs = [{"ik": "B"}, {"ik": "A"}, {"ik": "B"}]
    assert pl.logd_column(structs, {"A": 1.0, "B": 2.0}).tolist() == [2.0, 1.0, 2.0]


def test_augment_appends_one_last_column_and_refuses_misaligned_shapes():
    x = np.arange(6, dtype=float).reshape(3, 2)
    a = pl.augment(x, [10.0, 20.0, 30.0])
    assert a.shape == (3, 3) and a[:, :2].tolist() == x.tolist() and a[:, 2].tolist() == [10.0, 20.0, 30.0]
    with pytest.raises(pl.LStop):
        pl.augment(x, [1.0, 2.0])


def test_tail_error_report_counts_signed_bias_and_tenfold_misses_by_band():
    edges = [90.0, 99.0, 99.9]
    pb = [50.0, 95.0, 99.5, 99.95, 99.95]
    y = np.array([0.0, 0.0, 0.0, 0.0, 0.0])
    p = np.array([0.5, 1.0, -1.2, 2.0, 0.1])       # errors +0.5, +1.0, -1.2, +2.0, +0.1
    rep = {r["band"]: r for r in pl.tail_error_report(pb, y, p, edges)}
    assert rep["<90"]["n_tenfold_misses"] == 0 and rep["<90"]["bias_log10fu"] == pytest.approx(0.5)
    assert rep["90-<99"]["n_tenfold_misses"] == 1 and rep["90-<99"]["n_tenfold_overpredicted_fu"] == 1
    assert rep["99-<99.9"]["n_tenfold_underpredicted_fu"] == 1
    top = rep[">=99.9"]
    assert top["n"] == 2 and top["n_tenfold_misses"] == 1 and top["bias_log10fu"] == pytest.approx(1.05)


def test_empty_band_reports_none_not_zero():
    rep = pl.tail_error_report([50.0], [0.0], [0.1], [90.0, 99.0, 99.9])
    assert rep[3]["n"] == 0 and rep[3]["bias_log10fu"] is None


def test_authorization_is_required_before_anything_runs():
    class A:
        authorize_inference = False

    with pytest.raises(pl.LStop):
        pl.run_logd(A())


def test_reuses_the_d060_rule_unchanged_and_names_no_sealed_file():
    assert pl.pw.preference({"overall": {"mean": -0.01}, "bands": {
        0: {"mean": 0.0}, 1: {"mean": 0.0}, 2: {"mean": -0.02}, 3: {"mean": -0.03}}})["weighted_preferred"] is True
    text = (SCRIPTS / "ppb_logd.py").read_text()
    for banned in ("structures_test", "compounds.csv"):
        assert banned not in text


@pytest.mark.skipif(not REAL.exists(), reason="saved cpLogD predictions not present")
def test_real_predictions_file_parses_to_1288_finite_values():
    iks = [line.split("\t")[0] for line in REAL.read_text().splitlines()]
    out = pl.read_logd(REAL, REAL_SHA, iks)
    assert len(out) == 1288 and all(np.isfinite(v) for v in out.values())
