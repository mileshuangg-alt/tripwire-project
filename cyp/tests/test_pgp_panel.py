"""Tests for the P-gp panel read (pgp_panel) and the frozen winners config (D056). No encoder, no checkpoints."""
from __future__ import annotations

import inspect
import json
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pgp_panel as pp  # noqa: E402
import pgp_run as pr  # noqa: E402
import tdi_data as td  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "cyp/artifacts/d056_pgp/pgp_config_v1.json"
WINNERS = REPO / "cyp/artifacts/d056_pgp/pgp_winners_v1.json"


def write(tmp_path, text, name="p.csv"):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_panel_input_must_be_exactly_name_and_smiles_and_unique(tmp_path):
    assert [r["name"] for r in pp.read_panel(write(tmp_path, "name,smiles\na,C\nb,CC\n"))] == ["a", "b"]
    bad_inputs = ("name,smiles,label\na,C,1\n", "smiles,name\nC,a\n", "name,smiles\n", "name,smiles\na,C\na,CC\n",
                  "name,smiles\na,C\nb,C\n", "name,smiles\na,\n")
    for i, bad in enumerate(bad_inputs):
        with pytest.raises(pp.PanelStop):
            pp.read_panel(write(tmp_path, bad, name=f"bad{i}.csv"))


def test_flag_is_at_or_above_the_frozen_threshold():
    assert pp.flag_at([0.39, 0.4013, 0.9], 0.4013) == [False, True, True]


def test_panel_mode_has_no_test_path_and_needs_authorization():
    source = inspect.getsource(pp)
    assert "structures_test" not in source and "structures-test" not in source
    assert "--threshold" not in inspect.getsource(pp.main)      # the threshold is read from the winners config only

    class A:
        authorize_inference = False

    with pytest.raises(pp.PanelStop):
        pp.run_panel(A())


def test_frozen_winners_config_is_complete_and_consistent_with_the_records_when_present():
    cfg = pr.load_config(CONFIG, td.sha256_file(CONFIG))
    winners = pr.load_winners(WINNERS, td.sha256_file(WINNERS), cfg)
    assert winners["winner"] == "C" and set(winners["arm_to_model"]) == {"A", "B", "C", "D"}
    assert winners["lightgbm_params"] == cfg["arms"]["C"]["params"]
    assert winners["threshold"]["status"] == "ok" and winners["threshold"]["target_precision"] == 0.85
    assert winners["race"]["config_sha256"] == td.sha256_file(CONFIG)
    race_dir = REPO / winners["race"]["directory"]
    report = REPO / winners["threshold"]["report"]
    if not race_dir.is_dir() or not report.is_file():
        pytest.skip("race or threshold outputs are not present")
    assert td.sha256_file(race_dir / winners["race"]["summary_file"]) == winners["race"]["summary_sha256"]
    assert td.sha256_file(race_dir / "pgp_race_val_predictions.csv") == winners["race"]["val_predictions_sha256"]
    assert td.sha256_file(report) == winners["threshold"]["report_sha256"]
    frozen = json.loads(report.read_text())["result"]
    assert frozen["threshold"] == winners["threshold"]["value"]
    race = json.loads((race_dir / winners["race"]["summary_file"]).read_text())
    assert race["selection"]["winner"] == winners["winner"]
    assert td.sha256_file(REPO / "cyp/scripts/pgp_run.py") == winners["race"]["script_sha256"]
