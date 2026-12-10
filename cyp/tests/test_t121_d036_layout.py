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


def test_default_variant_is_the_unchanged_bce_layout():
    """Risk: the --variant switch silently moving the arm-2 (BCE) run roots or encoder paths."""
    assert layout.run_name(1) == "t121_d036_q_s1"
    assert layout.screen_run_dir(2) == f"{layout.STAGING}/t121_d036_q_s2_screen_run"
    assert layout.encoder_path(3) == f"{layout.STAGE1_OUT}/t121_s{layout.SEEDS[2]}/qhts_encoder.pt"
    pins = fake_pins()
    assert layout.screen_manifest(pins, layout.smoke_evidence(pins, H), 1, "b" * 64) == \
        layout.screen_manifest(pins, layout.smoke_evidence(pins, H), 1, "b" * 64, "bce")


def test_tobit_variant_uses_its_own_run_roots_and_encoders_and_passes_the_launcher_rules():
    """Risk: Tobit screening or cells writing into the arm-2 run roots, or reading the BCE encoders."""
    pins = fake_pins()
    ev = layout.smoke_evidence(pins, H)
    for replicate in (1, 2, 3):
        m = layout.screen_manifest(pins, ev, replicate, "b" * 64, "tobit")
        seed = layout.SEEDS[replicate - 1]
        assert m["output_dir"] == f"{layout.STAGING}/t121_d036_tobit_s{replicate}_screen_run"
        assert m["qhts_encoder"]["path"] == (
            f"{layout.STAGING}/d036_tobit_t121_stage1_20261208/out/t121_s{seed}/qhts_encoder.pt")
        assert m["pinned_files"]["qhts_encoder"] == {"path": m["qhts_encoder"]["path"], "sha256": "b" * 64}
        assert "d036_stage1_20261208" not in json.dumps(m)  # no path into the BCE stage-1 output
        launcher.validate_manifest(m)
    env = layout.cell_environment(2, pins, "tobit")
    assert env["CELL_RUN_ROOT"].endswith("t121_d036_tobit_s2_cells_run")
    assert env["SCREEN_SELECTION"].endswith("t121_d036_tobit_s2_screen_run/selected_screen_record.json")
    env = layout.cell_environment_with_selection(3, pins, "c" * 64, "d" * 64, "tobit")
    assert env["CELL_RUN_ROOT"].endswith("t121_d036_tobit_s3_cells_run") and env["SCREEN_SELECTION_SHA256"] == "c" * 64


def test_unknown_variant_refused():
    with pytest.raises(ValueError):
        layout.run_name(1, "nope")
