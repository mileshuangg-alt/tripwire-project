"""Tests for qhts_tobit.py (Tripwire-CYP-012, D036, deferred censored-regression arm).

Each test is tied to a concrete failure risk: a wrong Tobit likelihood (observed or censored branch,
sign, or a missing normalizing constant); the censored branch not behaving one-sidedly; masked cells
leaking into the loss, or a right-censoring mask being silently ignored; the learned sigma not
being in the optimizer so it never trains; the table loader turning a floor-less inactive into an
imputed value, an active without potency into a label, or reading the wrong hash; standardization
statistics drawn from validation cells or floors; the Tobit arm starting from a different encoder
initialization than the BCE arm (so the comparison would differ in more than the loss); the stage
output not loading into the consuming model; training starting without authorization. Writing
these tests is not a passing run.
"""
import json
import math
import sys
import tempfile
from pathlib import Path
import unittest

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cyp/scripts"))
import qhts_pretrain as q  # noqa: E402
import qhts_tobit as t  # noqa: E402


PROPOSAL = {"trial_index": 121, "config_name": "D007-T121", "sampled_config": {
    "batch_size": 16, "dropout": 0.4, "ffn_hidden_dim": 2000, "ffn_num_layers": 1,
    "final_lr_ratio": 0.24427727346003839, "init_lr_ratio": 0.017323283256612185,
    "max_lr": 0.0008245400010426866, "message_hidden_dim": 600, "message_passing_depth": 4,
    "warmup_epochs": 10}}


def phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def small_table(n=40, seed=0):
    """n molecules; every task has observed (active) and censored (inactive with floor) cells."""
    rng = np.random.RandomState(seed)
    smiles = ["C" * k + "O" * (k % 3) + "N" * (k % 2) for k in range(2, 2 + n)]
    ids = [f"M{i}" for i in range(n)]
    y = np.full((n, 4), np.nan)
    cen = np.zeros((n, 4), dtype=bool)
    floors = [4.243, 4.592, 4.942]
    for i in range(n):
        for j in range(4):
            r = rng.rand()
            if r < 0.45:
                y[i, j] = 5.5 + 0.7 * rng.randn()
            elif r < 0.9:
                y[i, j] = floors[rng.randint(3)]
                cen[i, j] = True
    y[::7, 1] = np.nan
    cen[::7, 1] = False
    # guarantee the per-partition requirement (validation = every 5th molecule)
    for j in range(4):
        for i in (0, 5):
            y[i, j], cen[i, j] = 5.0, False
        for i in (10, 15):
            y[i, j], cen[i, j] = 4.5, True
        for i in (1, 2):
            y[i, j], cen[i, j] = 5.2 + 0.1 * i, False
        for i in (3, 4):
            y[i, j], cen[i, j] = 4.6, True
    assign = {n_: {"cluster_id": k, "partition": "validation" if k % 5 == 0 else "train"}
              for k, n_ in enumerate(ids)}
    return ids, smiles, y, cen, assign


class TobitTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.c0 = q.arm_config("c0", 20261101)

    def test_loss_matches_closed_form(self):
        mean, ls, target = 0.3, math.log(0.8), 0.9
        sigma = 0.8
        z = (target - mean) / sigma
        observed = -(-0.5 * z * z - math.log(sigma) - 0.5 * math.log(2 * math.pi))
        got = t.tobit_unreduced(torch.tensor([mean], dtype=torch.float64), torch.tensor([ls], dtype=torch.float64),
                                torch.tensor([target], dtype=torch.float64), torch.tensor([False]))
        self.assertAlmostEqual(float(got), observed, places=10)
        censored = -math.log(phi(z))
        got = t.tobit_unreduced(torch.tensor([mean], dtype=torch.float64), torch.tensor([ls], dtype=torch.float64),
                                torch.tensor([target], dtype=torch.float64), torch.tensor([True]))
        self.assertAlmostEqual(float(got), censored, places=10)

    def test_censored_branch_is_one_sided_and_stable(self):
        ls = torch.zeros(1, dtype=torch.float64)
        floor = torch.tensor([0.0], dtype=torch.float64)
        cen = torch.tensor([True])
        losses = [float(t.tobit_unreduced(torch.tensor([m], dtype=torch.float64), ls, floor, cen))
                  for m in (-6.0, -2.0, 0.0, 2.0, 6.0)]
        self.assertTrue(all(a < b for a, b in zip(losses, losses[1:])))  # grows as the prediction passes the floor
        self.assertLess(losses[0], 1e-6)                                   # far below the floor costs ~nothing
        self.assertTrue(np.isfinite(float(t.tobit_unreduced(
            torch.tensor([60.0], dtype=torch.float64), ls, floor, cen))))  # no overflow far above it

    def test_loss_module_masking_pooled_mean_and_gt_mask(self):
        loss = t.TobitLoss()
        preds = torch.zeros(2, 2, 2)
        preds[0, :, 0] = torch.tensor([0.0, 1.0])
        targets = torch.tensor([[0.5, 7.0], [1.0, -1.0]])
        mask = torch.tensor([[True, False], [True, True]])
        lt = torch.tensor([[False, False], [True, False]])
        loss.update(preds, targets, mask, None, lt, None)
        expected = np.mean([float(t.tobit_unreduced(preds[0, 0, 0], preds[0, 0, 1], targets[0, 0], lt[0, 0])),
                            float(t.tobit_unreduced(preds[1, 0, 0], preds[1, 0, 1], targets[1, 0], lt[1, 0])),
                            float(t.tobit_unreduced(preds[1, 1, 0], preds[1, 1, 1], targets[1, 1], lt[1, 1]))])
        self.assertAlmostEqual(float(loss.compute()), float(expected), places=5)  # masked cell excluded
        with self.assertRaises(ValueError):
            t.TobitLoss().update(preds, targets, mask, None, lt, torch.ones_like(lt))

    def test_table_loader_active_censored_masked_and_guards(self):
        header = ("qhts_id,smiles," + ",".join(f"{i}_{k}" for i in q.QHTS_TASKS
                                                 for k in ("outcome", "pAC50", "floor_pAC50")) + "\n")
        # columns per task: outcome, pAC50, floor
        def row(name, cells):
            return name + ",CCO," + ",".join(cells) + "\n"
        none = ["", "", ""]
        p = self.tmp / "t.csv"
        p.write_text(header
                     + row("A", ["1", "6.5", "", "0", "", "4.94", "0", "", "", *none])        # active, floored inactive, floorless inactive, untested
                     + row("B", [*none, *none, *none, "1", "5.0", ""]))
        ids, smi, y, cen = t.load_tobit_table(p, expected_sha256=q.sha256_file(p))
        self.assertEqual(ids, ["A", "B"])
        self.assertEqual((y[0, 0], bool(cen[0, 0])), (6.5, False))          # active -> observed
        self.assertEqual((y[0, 1], bool(cen[0, 1])), (4.94, True))          # inactive with floor -> censored
        self.assertTrue(np.isnan(y[0, 2]) and not cen[0, 2])                # inactive without floor -> masked, not imputed
        self.assertTrue(np.isnan(y[0, 3]) and not cen[0, 3])                # untested
        with self.assertRaises(ValueError):
            t.load_tobit_table(p, expected_sha256="0" * 64)
        p.write_text(header + row("A", ["1", "", "", *none, *none, *none]))   # active without pAC50
        with self.assertRaises(ValueError):
            t.load_tobit_table(p, expected_sha256=q.sha256_file(p))
        p.write_text(header + row("A", ["0", "", "", *none, *none, *none]))   # nothing usable for the compound
        with self.assertRaises(ValueError):
            t.load_tobit_table(p, expected_sha256=q.sha256_file(p))

    def test_standardizer_uses_train_actives_only(self):
        y = np.array([[5.0, 5.0, 5.0, 5.0], [7.0, 7.0, 7.0, 7.0], [4.243] * 4, [100.0] * 4])
        cen = np.array([[False] * 4, [False] * 4, [True] * 4, [False] * 4])
        stats = t.fit_standardizer(y, cen, [0, 1, 2])   # row 2 is a floor, row 3 is outside the train partition
        for task in q.QHTS_TASKS:
            self.assertAlmostEqual(stats[task]["mean"], 6.0)
            self.assertAlmostEqual(stats[task]["std"], 1.0)
        z = t.standardize(y, stats)
        self.assertAlmostEqual(z[2, 0], (4.243 - 6.0) / 1.0)  # floors use the same transform
        with self.assertRaises(ValueError):
            t.fit_standardizer(np.array([[5.0] * 4, [5.0] * 4]), np.zeros((2, 4), dtype=bool), [0, 1])

    def test_nll_per_task_masks_unlabeled_and_macros(self):
        mean = np.zeros((3, 2))
        targets = np.array([[0.0, np.nan], [1.0, 0.5], [2.0, 0.0]])
        cen = np.array([[False, False], [False, True], [True, False]])
        macro, per = t.tobit_nll_per_task(mean, np.zeros(2), targets, cen)
        c = 0.5 * math.log(2 * math.pi)
        self.assertAlmostEqual(per[0], np.mean([c, 0.5 + c, -math.log(phi(2.0))]), places=8)
        self.assertAlmostEqual(per[1], np.mean([-math.log(phi(0.5)), c]), places=8)
        self.assertAlmostEqual(macro, (per[0] + per[1]) / 2)

    def test_training_requires_authorization(self):
        ids, smiles, y, cen, assign = small_table()
        prepared = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.c0, seed=20261101,
                                         output_dir=self.tmp / "s0", validation_assignments=assign)
        with self.assertRaises(RuntimeError):
            t.fit_tobit_stage(prepared, epochs=1, dataset_sha256="d" * 64, arm="c0", accelerator="cpu")

    def test_stage_requires_observed_and_censored_in_each_partition(self):
        ids, smiles, y, cen, assign = small_table()
        cen2 = cen.copy()
        val = [i for i, n in enumerate(ids) if assign[n]["partition"] == "validation"]
        y2 = y.copy()
        for i in val:
            y2[i, 0] = 5.0 if np.isfinite(y2[i, 0]) else np.nan
            cen2[i, 0] = False                       # no censored cell left in validation for task 0
        with self.assertRaises(ValueError):
            t.prepare_tobit_stage(table=(ids, smiles, y2, cen2), config=self.c0, seed=20261101,
                                  output_dir=self.tmp / "s1", validation_assignments=assign)

    def test_encoder_initialization_matches_bce_arm_for_same_seed(self):
        ids, smiles, y, cen, assign = small_table()
        binary = np.where(np.isfinite(y), (~cen).astype(float), np.nan)
        pb = q.prepare_qhts_stage(table=(ids, smiles, binary), config=self.c0, seed=20261101,
                                  output_dir=self.tmp / "bce", validation_assignments=assign)
        pt = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.c0, seed=20261101,
                                   output_dir=self.tmp / "tobit", validation_assignments=assign)
        sb = pb["model"].message_passing.state_dict()
        st = pt["model"].message_passing.state_dict()
        self.assertEqual(list(sb), list(st))
        for k in sb:
            self.assertTrue(torch.equal(sb[k], st[k]), k)

    def test_tiny_stage_end_to_end_trains_sigma_and_loads_into_consumer(self):
        ids, smiles, y, cen, assign = small_table()
        prepared = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.c0, seed=20261101,
                                         output_dir=self.tmp / "stage", validation_assignments=assign)
        model = prepared["model"]
        sigma_param = model.predictor.log_sigma
        self.assertTrue(any(p is sigma_param for p in model.parameters()))   # reachable by the optimizer
        self.assertTrue(torch.equal(sigma_param.detach(), torch.zeros(4)))
        rec = t.fit_tobit_stage(prepared, epochs=2, dataset_sha256="d" * 64, arm="c0",
                                authorize_training=True, accelerator="cpu")
        self.assertFalse(torch.equal(sigma_param.detach(), torch.zeros(4)))   # sigma was actually trained
        self.assertIn(rec["selected_epoch"], (0, 1))
        self.assertEqual(len(rec["history"]), 2)
        self.assertEqual(len(rec["history"][0]["sigma_standardized"]), 4)
        self.assertEqual(rec["selected_macro_val_tobit_nll"],
                         min(h["macro_val_tobit_nll"] for h in rec["history"]))
        enc = q.QhtsEncoder.load(rec["encoder_path"], expected_sha256=rec["encoder_sha256"])
        self.assertEqual((enc.provenance["arm"], enc.provenance["loss_form"]), ("c0", "tobit"))
        # the file is consumed exactly as a BCE-arm encoder: strict load into a fresh consuming model
        consumer = q.build_qhts_model(self.c0)
        report = q.apply_qhts_encoder(consumer, enc, self.c0)
        self.assertEqual(report["arm"], "c0")
        for k, v in consumer.message_passing.state_dict().items():
            self.assertTrue(torch.equal(v, enc.state_dict[k]), k)
        self.assertTrue(all(p.requires_grad for p in consumer.message_passing.parameters()))
        with self.assertRaises(ValueError):  # output directory not reused
            t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.c0, seed=20261101,
                                  output_dir=self.tmp / "stage", validation_assignments=assign)
        record_on_disk = json.loads((self.tmp / "stage" / "qhts_stage_record.json").read_text())
        self.assertEqual(record_on_disk["loss_form"], "tobit")


class TobitT121Tests(unittest.TestCase):
    """Updated-T121 architecture (trial_121 proposal) for the Tobit stage 1. Risks: the Tobit head or
    loss only working for the C0 sizes (message 300, FFN 2 layers) and failing on T121's (message 600,
    depth 4, FFN 2000 x 1, dropout 0.4, batch 16); a T121 encoder loading into the C0 consumer, or the
    reverse; the T121 Tobit arm starting from another encoder initialization than the T121 BCE arm."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        pp = self.tmp / "proposal.json"
        pp.write_text(json.dumps(PROPOSAL))
        self.t121 = q.arm_config("t121", 20261101, proposal_path=pp)
        self.c0 = q.arm_config("c0", 20261101)

    def test_tiny_fit_encoder_loads_strictly_into_the_t121_consumer_and_not_the_c0_one(self):
        ids, smiles, y, cen, assign = small_table()
        prepared = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.t121, seed=20261101,
                                         output_dir=self.tmp / "stage", validation_assignments=assign)
        rec = t.fit_tobit_stage(prepared, epochs=2, dataset_sha256="d" * 64, arm="t121",
                                authorize_training=True, accelerator="cpu")
        self.assertTrue(np.isfinite([h["macro_val_tobit_nll"] for h in rec["history"]]).all())
        enc = q.QhtsEncoder.load(rec["encoder_path"], expected_sha256=rec["encoder_sha256"])
        self.assertEqual((enc.provenance["arm"], enc.provenance["loss_form"]), ("t121", "tobit"))
        consumer = q.build_qhts_model(self.t121)
        self.assertEqual(q.apply_qhts_encoder(consumer, enc, self.t121)["arm"], "t121")
        for k, v in consumer.message_passing.state_dict().items():
            self.assertTrue(torch.equal(v, enc.state_dict[k]), k)
        with self.assertRaises(ValueError):  # a T121 encoder must not load into the C0 architecture
            q.apply_qhts_encoder(q.build_qhts_model(self.c0), enc, self.c0)

    def test_encoder_initialization_matches_bce_arm_for_same_seed_t121(self):
        ids, smiles, y, cen, assign = small_table()
        binary = np.where(np.isfinite(y), (~cen).astype(float), np.nan)
        pb = q.prepare_qhts_stage(table=(ids, smiles, binary), config=self.t121, seed=20261101,
                                  output_dir=self.tmp / "bce", validation_assignments=assign)
        pt = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=self.t121, seed=20261101,
                                   output_dir=self.tmp / "tobit", validation_assignments=assign)
        sb, st_ = pb["model"].message_passing.state_dict(), pt["model"].message_passing.state_dict()
        self.assertEqual(list(sb), list(st_))
        for k in sb:
            self.assertTrue(torch.equal(sb[k], st_[k]), k)


if __name__ == "__main__":
    unittest.main()
