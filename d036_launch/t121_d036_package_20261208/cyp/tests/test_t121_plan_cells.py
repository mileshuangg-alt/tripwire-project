from pathlib import Path
import hashlib
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import t121_plan_cells as planner


class PlanTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.proposal = self.root / "proposal.json"
        self.proposal.write_text('{"trial_index": 121}')
        self.sha = hashlib.sha256(self.proposal.read_bytes()).hexdigest()
        self.calls = []

    def prepare(self, count=150):
        def prepare_trial_cells(root, trial_index, *, fidelity):
            self.calls.append((Path(root), trial_index, fidelity))
            return [{"cell_index": i} for i in range(count)]
        return prepare_trial_cells

    def plan(self, **overrides):
        arguments = dict(
            run_root=self.root / "run", proposal_path=self.proposal,
            proposal_sha256=self.sha, prepare_trial_cells=self.prepare(),
        )
        arguments.update(overrides)
        return planner.plan_cells(**arguments)

    def test_proposal_is_copied_and_full_fidelity_is_requested(self):
        self.assertEqual(len(self.plan()), 150)
        self.assertEqual(self.calls, [(self.root / "run", 121, "full")])
        copied = self.root / "run/trials/trial_121/proposal.json"
        self.assertEqual(copied.read_bytes(), self.proposal.read_bytes())

    def test_wrong_proposal_hash_blocks_before_anything_is_written(self):
        with self.assertRaisesRegex(ValueError, "pinned SHA-256"):
            self.plan(proposal_sha256="0" * 64)
        self.assertFalse((self.root / "run").exists())
        self.assertEqual(self.calls, [])

    def test_existing_plan_directory_is_not_reused(self):
        self.plan()
        with self.assertRaises(FileExistsError):
            self.plan()

    def test_partial_matrix_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "0-149"):
            self.plan(prepare_trial_cells=self.prepare(count=30))


if __name__ == "__main__":
    unittest.main()
