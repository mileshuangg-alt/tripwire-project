import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import c0_qhts_plan_cells as plan  # noqa: E402

KEYS = [(r, f, 20261101 + s) for s in range(3) for r in range(1, 6) for f in range(1, 11)]


def proposal(tmp_path, name="C0"):
    path = tmp_path / "p.json"
    path.write_text(json.dumps({"config_name": name}))
    return path, plan.sha256_file(path)


def test_plan_matches_frozen_rows_and_layout(tmp_path):
    path, digest = proposal(tmp_path)
    frozen = [(i, *k) for i, k in enumerate(KEYS)]
    plans = plan.plan_cells(run_root=tmp_path / "run", proposal_path=path, proposal_sha256=digest,
                            cell_keys=KEYS, frozen_keys=frozen)
    assert len(plans) == 150
    cell = json.loads((tmp_path / "run/trials/trial_001/cells/cell_149/cell_plan.json").read_text())
    assert cell["trial_index"] == 1 and cell["cell_index"] == 149 and cell["seed"] == KEYS[149][2]
    assert (tmp_path / "run/trials/trial_001/cell_array_ready.json").exists()


def test_grid_must_equal_the_frozen_c0_rows(tmp_path):
    path, digest = proposal(tmp_path)
    frozen = [(i, *k) for i, k in enumerate(KEYS)]
    frozen[7] = (7, 9, 9, 9)
    with pytest.raises(ValueError):
        plan.plan_cells(run_root=tmp_path / "run", proposal_path=path, proposal_sha256=digest,
                        cell_keys=KEYS, frozen_keys=frozen)


def test_wrong_proposal_hash_or_config_refused(tmp_path):
    path, digest = proposal(tmp_path)
    frozen = [(i, *k) for i, k in enumerate(KEYS)]
    with pytest.raises(ValueError):
        plan.plan_cells(run_root=tmp_path / "a", proposal_path=path, proposal_sha256="0" * 64,
                        cell_keys=KEYS, frozen_keys=frozen)
    other, other_digest = proposal(tmp_path, name="D007-T121")
    with pytest.raises(ValueError):
        plan.plan_cells(run_root=tmp_path / "b", proposal_path=other, proposal_sha256=other_digest,
                        cell_keys=KEYS, frozen_keys=frozen)


def test_existing_plan_directory_is_not_reused(tmp_path):
    path, digest = proposal(tmp_path)
    frozen = [(i, *k) for i, k in enumerate(KEYS)]
    plan.plan_cells(run_root=tmp_path / "run", proposal_path=path, proposal_sha256=digest, cell_keys=KEYS, frozen_keys=frozen)
    with pytest.raises(FileExistsError):
        plan.plan_cells(run_root=tmp_path / "run", proposal_path=path, proposal_sha256=digest, cell_keys=KEYS, frozen_keys=frozen)
