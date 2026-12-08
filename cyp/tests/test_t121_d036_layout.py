import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import t121_d036_layout as layout  # noqa: E402
import t121_screen_chain_run as launcher  # noqa: E402

H = "a" * 64


def fake_pins():
    roles = {r: {"path": f"{layout.Q_PACKAGE}/{rel}", "sha256": H} for r, rel in layout.Q_EDITED_ROLES.items()}
    roles["proposal"] = {"path": f"{layout.Q_PACKAGE}/inputs/trial_121_proposal.json", "sha256": H}
    roles["executor_cell_fit"] = {"path": f"{layout.Q_PACKAGE}/executor_source/cyp007_cell_fit.py", "sha256": H}
    for r in ("weighted_training", "screen_stage"):
        roles[r] = {"path": roles[r]["path"], "sha256": H}
    return {
        "package_root": layout.Q_PACKAGE, "pinned_files": roles,
        "screen_inputs": {"screen_path": "/s", "identity_path": "/i", "similarity_path": "/m", "contract_path": "/c"},
        "proposal_path": roles["proposal"]["path"], "executor_source_sha256": H,
        "smoke_check": {"result_path": f"{layout.Q_PACKAGE}/results/d036_qhts_smoke/result.json", "check_py_sha256": H},
    }


def test_manifest_matches_launcher_rules_and_pins_the_encoder():
    pins = fake_pins()
    ev = layout.smoke_evidence(pins, H)
    for replicate in (1, 2, 3):
        m = layout.screen_manifest(pins, ev, replicate, "b" * 64)
        assert m["training_seed"] == layout.SEEDS[replicate - 1]
        assert m["qhts_encoder"]["path"].endswith(f"t121_s{layout.SEEDS[replicate - 1]}/qhts_encoder.pt")
        assert m["pinned_files"]["qhts_encoder"]["sha256"] == "b" * 64
        launcher.validate_manifest(m)


def test_encoder_hash_must_be_lowercase_hex():
    pins = fake_pins()
    with pytest.raises(ValueError):
        layout.screen_manifest(pins, layout.smoke_evidence(pins, H), 1, "B" * 64)
    with pytest.raises(ValueError):
        layout.smoke_evidence(pins, "short")


def test_replicate_out_of_range_refused():
    pins = fake_pins()
    with pytest.raises(ValueError):
        layout.screen_manifest(pins, layout.smoke_evidence(pins, H), 4, "b" * 64)


def test_cell_environment_has_no_qhts_or_chemeleon_arguments():
    env = layout.cell_environment(2, fake_pins())
    assert env["CELL_RUN_ROOT"].endswith("t121_d036_q_s2_cells_run")
    assert not any("QHTS" in k or "CHEMELEON" in k for k in env)


def test_cell_environment_with_selection_requires_hex_and_exports_cleanly():
    pins = fake_pins()
    env = layout.cell_environment_with_selection(1, pins, "c" * 64, "d" * 64)
    assert env["SCREEN_SELECTION_SHA256"] == "c" * 64 and env["HELPERS_SHA256"] == "d" * 64
    assert env["PROPOSAL_SHA256"] == pins["pinned_files"]["proposal"]["sha256"]
    with pytest.raises(ValueError):
        layout.cell_environment_with_selection(1, pins, "C" * 64, "d" * 64)
    text = layout.shell_exports(env)
    assert "export CELL_RUN_ROOT=" in text and text.count("\n") == len(env)
