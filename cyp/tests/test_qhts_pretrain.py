"""Tests for qhts_pretrain.py and c0_qhts_cell.py (Tripwire-CYP-012, D036).

Each test is tied to a concrete failure risk: a changed or wrong-arm encoder file being loaded; an
encoder whose shape differs from the consuming arm loading partially; the encoder not carrying over
exactly, or becoming frozen; the pretraining head leaking into the consuming model; training starting
without authorization; a label becoming a number it should not; the C0 cell runner using another
seed's encoder, overwriting a started cell or running with a non-C0 proposal. Writing these tests is
not a passing run.
"""
import json
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cyp/scripts"))
import qhts_pretrain as q  # noqa: E402
import c0_qhts_cell as cell  # noqa: E402

PROPOSAL = {"trial_index": 121, "config_name": "D007-T121", "sampled_config": {
    "batch_size": 16, "dropout": 0.4, "ffn_hidden_dim": 2000, "ffn_num_layers": 1,
    "final_lr_ratio": 0.24427727346003839, "init_lr_ratio": 0.017323283256612185,
    "max_lr": 0.0008245400010426866, "message_hidden_dim": 600, "message_passing_depth": 4,
    "warmup_epochs": 10}}


def write_encoder(path, config, arm, seed):
    model = q.build_qhts_model(config)
    state = {k: v.clone() for k, v in model.message_passing.state_dict().items()}
    torch.save({"state_dict": state, "hyper_parameters": q.encoder_hyper_parameters(config),
                "provenance": {"seed": seed, "arm": arm, "selected_epoch": 3}}, path)
    return model


class QhtsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        pp = self.tmp / "proposal.json"
        pp.write_text(json.dumps(PROPOSAL))
        self.t121 = q.arm_config("t121", 20261101, proposal_path=pp)
        self.c0 = q.arm_config("c0", 20261101)

    def load(self, config, arm="t121", seed=20261101):
        p = self.tmp / f"enc_{arm}_{seed}.pt"
        write_encoder(p, config, arm, seed)
        return q.QhtsEncoder.load(p, expected_sha256=q.sha256_file(p))

    def test_hash_mismatch_refused(self):
        p = self.tmp / "e.pt"
        write_encoder(p, self.t121, "t121", 20261101)
        with self.assertRaises(ValueError):
            q.QhtsEncoder.load(p, expected_sha256="0" * 64)

    def test_encoder_carries_over_exactly_and_stays_trainable(self):
        enc = self.load(self.t121)
        from chemprop import models  # noqa: F401
        from cyp002_model import build_cyp002_model
        from cyp002_config import CYP002_VARIANT_STOCK
        target = build_cyp002_model(self.t121, CYP002_VARIANT_STOCK, output_scaler=None)
        head_before = {k: v.clone() for k, v in target.predictor.state_dict().items()}
        q.apply_qhts_encoder(target, enc, self.t121)
        for k, v in target.message_passing.state_dict().items():
            self.assertTrue(torch.equal(v, enc.state_dict[k]), k)
        for k, v in target.predictor.state_dict().items():  # head untouched (fresh)
            self.assertTrue(torch.equal(v, head_before[k]), k)
        self.assertTrue(all(p.requires_grad for p in target.message_passing.parameters()))

    def test_pretraining_encoder_state_matches_consuming_model_keys(self):
        from cyp002_model import build_cyp002_model
        from cyp002_config import CYP002_VARIANT_STOCK
        for cfg in (self.t121, self.c0):
            a = set(q.build_qhts_model(cfg).message_passing.state_dict())
            b = set(build_cyp002_model(cfg, CYP002_VARIANT_STOCK, output_scaler=None).message_passing.state_dict())
            self.assertEqual(a, b)

    def test_wrong_arm_architecture_refused(self):
        from cyp002_model import build_cyp002_model
        from cyp002_config import CYP002_VARIANT_STOCK
        enc = self.load(self.c0, arm="c0")
        self.assertNotEqual(q.encoder_hyper_parameters(self.c0), q.encoder_hyper_parameters(self.t121))
        target = build_cyp002_model(self.t121, CYP002_VARIANT_STOCK, output_scaler=None)
        with self.assertRaises(ValueError):
            q.apply_qhts_encoder(target, enc, self.t121)

    def test_training_requires_authorization(self):
        with self.assertRaises(RuntimeError):
            q.fit_qhts_stage({}, epochs=1, dataset_sha256="x", arm="t121")

    def test_masked_bce(self):
        p = np.array([[0.9, 0.5], [0.1, 0.5]])
        t = np.array([[1.0, np.nan], [0.0, 1.0]])
        macro, per = q.masked_bce_per_task(p, t)
        self.assertAlmostEqual(per[0], -np.log(0.9), places=6)
        self.assertAlmostEqual(per[1], -np.log(0.5), places=6)
        self.assertAlmostEqual(macro, (per[0] + per[1]) / 2)

    def test_table_loader_labels_and_hash(self):
        p = self.tmp / "t.csv"
        p.write_text("qhts_id,smiles,CYP1A2_outcome,CYP2C9_outcome,CYP2D6_outcome,CYP3A4_outcome\n"
                     "A,CCO,1,,0,\nB,CCC,,,,1\n")
        ids, smi, y = q.load_qhts_table(p, expected_sha256=q.sha256_file(p))
        self.assertEqual(ids, ["A", "B"])
        self.assertEqual(y[0, 0], 1.0)
        self.assertTrue(np.isnan(y[0, 1]) and y[0, 2] == 0.0 and y[1, 3] == 1.0)
        with self.assertRaises(ValueError):
            q.load_qhts_table(p, expected_sha256="0" * 64)
        p.write_text("qhts_id,smiles,CYP1A2_outcome,CYP2C9_outcome,CYP2D6_outcome,CYP3A4_outcome\nA,CCO,,,,\n")
        with self.assertRaises(ValueError):
            q.load_qhts_table(p, expected_sha256=q.sha256_file(p))

    def test_tiny_stage_one_end_to_end(self):
        """Real chemprop path on 40 molecules, 2 epochs: selects an epoch, writes a loadable encoder."""
        rng = np.random.RandomState(0)
        smiles = ["C" * n + "O" * (n % 3) + "N" * (n % 2) for n in range(2, 42)]
        ids = [f"M{i}" for i in range(40)]
        y = rng.randint(0, 2, size=(40, 4)).astype(float)
        y[::7, 1] = np.nan
        assign = {n: {"cluster_id": i, "partition": "validation" if i % 5 == 0 else "train"} for i, n in enumerate(ids)}
        prepared = q.prepare_qhts_stage(table=(ids, smiles, y), config=self.c0, seed=20261101,
                                        output_dir=self.tmp / "stage", validation_assignments=assign)
        rec = q.fit_qhts_stage(prepared, epochs=2, dataset_sha256="d" * 64, arm="c0", authorize_training=True, accelerator="cpu")
        self.assertIn(rec["selected_epoch"], (0, 1))
        self.assertEqual(len(rec["history"]), 2)
        enc = q.QhtsEncoder.load(rec["encoder_path"], expected_sha256=rec["encoder_sha256"])
        self.assertEqual(enc.provenance["arm"], "c0")
        with self.assertRaises(ValueError):  # output directory not reused
            q.prepare_qhts_stage(table=(ids, smiles, y), config=self.c0, seed=20261101,
                                 output_dir=self.tmp / "stage", validation_assignments=assign)


class C0CellProtocolTests(unittest.TestCase):
    def make_ops(self, tmp, trial_cfg="C0", seed=20261101, fail=False):
        trial_dir = tmp / "trials" / "trial_001"
        cell_dir = trial_dir / "cells" / "cell_000"
        cell_dir.mkdir(parents=True)
        (cell_dir / "cell_plan.json").write_text(json.dumps(
            {"trial_index": 1, "cell_index": 0, "repetition": 1, "fold": 1, "seed": seed}))
        (trial_dir / "proposal.json").write_text(json.dumps(
            {"config_name": trial_cfg, "sampled_config": {"x": 1}}))
        (tmp / "m").mkdir()
        (tmp / "m" / "rep_01_fold_01.json").write_text(json.dumps(
            {"repetition": 1, "fold": 1, "training_seeds": [20261101, 20261102, 20261103]}))
        (tmp / "d.csv").write_text("a\n1\n")
        applied = []
        ckpt = cell_dir / "fit" / "best.ckpt"

        def fit_cell(prefit_state, checkpoint_dir):
            if fail:
                raise RuntimeError("boom")
            checkpoint_dir.mkdir(parents=True)
            ckpt.write_bytes(b"x")
            return {"checkpoint_path": str(ckpt), "best_validation": {"macro_st_rae": 0.5},
                    "epochs_completed": 1, "validation_history": []}

        ops = SimpleNamespace(
            read_csv=lambda p: None,
            read_json=lambda p: json.loads(Path(p).read_text()),
            write_json_atomic=lambda p, d: Path(p).write_text(json.dumps(d)),
            write_json_exclusive=lambda p, d: open(p, "x").write(json.dumps(d)),
            sha256_file=lambda p: q.sha256_file(p),
            cell_paths=lambda root, t, c: (trial_dir, cell_dir),
            route_fold=lambda **k: {"training_dataframe": 1, "validation_dataframe": 2},
            build_prefit=lambda **k: {"config": "cfg", "model": "model"},
            fit_cell=fit_cell,
            apply_encoder=lambda m, e, c: applied.append(e.sha256) or {"encoder_sha256": e.sha256},
        )
        return ops, applied, cell_dir

    def enc(self, seed, arm="c0"):
        return SimpleNamespace(provenance={"seed": seed, "arm": arm}, sha256="h%d" % seed)

    def run_cell(self, tmp, ops, encoders, authorize=True):
        return cell.run_c0_qhts_cell(
            run_root=tmp, trial_index=1, cell_index=0, dataset_path=tmp / "d.csv",
            original_split_path=tmp / "d.csv", split_manifest_root=tmp / "m",
            qhts_encoders_by_seed=encoders, authorize_training=authorize, ops=ops)

    def test_uses_own_seed_encoder_and_writes_protocol_files(self):
        tmp = Path(tempfile.mkdtemp())
        ops, applied, cell_dir = self.make_ops(tmp)
        res = self.run_cell(tmp, ops, {20261101: self.enc(20261101), 20261102: self.enc(20261102)})
        self.assertEqual(applied, ["h20261101"])
        self.assertEqual(res["macro_st_rae"], 0.5)
        for name in ("STARTED.json", "COMPLETED.json", "result.json", "provenance.json"):
            self.assertTrue((cell_dir / name).exists(), name)

    def test_refuses_without_authorization_wrong_config_wrong_seed_or_arm(self):
        tmp = Path(tempfile.mkdtemp())
        ops, _, _ = self.make_ops(tmp)
        with self.assertRaises(RuntimeError):
            self.run_cell(tmp, ops, {20261101: self.enc(20261101)}, authorize=False)
        with self.assertRaises(RuntimeError):  # no encoder for this cell's seed
            self.run_cell(tmp, ops, {20261102: self.enc(20261102)})
        with self.assertRaises(RuntimeError):  # encoder of the T121 arm
            self.run_cell(tmp, ops, {20261101: self.enc(20261101, arm="t121")})
        tmp2 = Path(tempfile.mkdtemp())
        ops2, _, _ = self.make_ops(tmp2, trial_cfg="D007-T121")
        with self.assertRaises(RuntimeError):
            self.run_cell(tmp2, ops2, {20261101: self.enc(20261101)})

    def test_failure_leaves_incomplete_and_blocks_rerun(self):
        tmp = Path(tempfile.mkdtemp())
        ops, _, cell_dir = self.make_ops(tmp, fail=True)
        with self.assertRaises(RuntimeError):
            self.run_cell(tmp, ops, {20261101: self.enc(20261101)})
        self.assertTrue((cell_dir / "INCOMPLETE.json").exists())
        with self.assertRaises(RuntimeError):  # STARTED without COMPLETED
            self.run_cell(tmp, ops, {20261101: self.enc(20261101)})


if __name__ == "__main__":
    unittest.main()
