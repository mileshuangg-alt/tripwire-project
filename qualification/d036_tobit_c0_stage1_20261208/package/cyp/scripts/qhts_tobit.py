"""D036 stage 1, censored-regression (Tobit) variant: qHTS CYP-panel pretraining of the encoder (opt-in).

Nothing here runs unless called explicitly; fitting needs authorize_training=True. Decisions this
implements (notes/Decisions.md, D036 parts of 2026-12-08 on the deferred censored-regression arm):
Tobit censored regression on pAC50 with a learned noise scale (sigma) per isoform; actives are
observed values treated equally; inactives are left-censored at a per-compound floor; inconclusive
records are excluded; the epoch is chosen by the lowest macro validation Tobit NLL; everything else
(architecture, schedule, 50 epochs, Butina validation split, encoder-only transfer, unfrozen
fine-tune) is the BCE arm's, so the comparison differs only in the loss.

Targets are standardized per isoform with the mean and standard deviation of the TRAIN-partition
actives; floors use the same transform. Sigma lives in the predictor (4 parameters, log sigma, start
0), is part of the model's parameters and so of its optimizer, and is discarded with the head. The
loss is stateless: it reads (mean, log sigma) from a two-channel prediction, as chemprop's own
mean-variance head does, so chemprop's metric clone cannot hold a stale copy of sigma.

Only the message-passing encoder is carried forward, in the same file format as the BCE arm
(qhts_pretrain.QhtsEncoder), so the C0 cell runner consumes it unchanged.
"""
from __future__ import annotations

import copy
import csv
import json
import math
from pathlib import Path

import numpy as np
import torch
from torch import nn

from chemprop import data, featurizers, models
from chemprop import nn as cnn
from chemprop.nn.ffn import MLP
from chemprop.nn.metrics import ChempropMetric
from chemprop.nn.predictors import RegressionFFN

from qhts_pretrain import QHTS_TASKS, encoder_hyper_parameters, sha256_file, validation_split

HALF_LOG_2PI = 0.5 * math.log(2.0 * math.pi)


def tobit_unreduced(mean, log_sigma, target, censored):
    """Per-cell negative log-likelihood. Observed cell: Gaussian. Left-censored cell (latent value is
    at most `target`, the floor): -log Phi((target - mean) / sigma). Elementwise; no masking."""
    z = (target - mean) * torch.exp(-log_sigma)
    observed = 0.5 * z * z + log_sigma + HALF_LOG_2PI
    return torch.where(censored, -torch.special.log_ndtr(z), observed)


class TobitLoss(ChempropMetric):
    """Training loss and metric clone. preds: b x t x 2 = (mean, log sigma); targets standardized."""

    def _calc_unreduced_loss(self, preds, targets, mask, weights, lt_mask, gt_mask):
        if bool(gt_mask.any()):
            raise ValueError("Tobit loss is left-censored only; gt_mask must be empty.")
        return tobit_unreduced(preds[..., 0], preds[..., 1], targets, lt_mask)


class TobitFFN(RegressionFFN):
    """Four-task regression head with one learned log sigma per task (n_tasks parameters)."""

    n_targets = 2
    _T_default_criterion = TobitLoss

    def __init__(self, n_tasks=1, input_dim=300, hidden_dim=300, n_layers=1, dropout=0.0,
                 activation="relu", **kwargs):
        super().__init__(n_tasks=n_tasks, input_dim=input_dim, hidden_dim=hidden_dim, n_layers=n_layers,
                         dropout=dropout, activation=activation, criterion=TobitLoss(), **kwargs)
        # The base class sizes the FFN for two channels per task; only the mean is predicted here.
        self.ffn = MLP.build(input_dim, n_tasks, hidden_dim, n_layers, dropout, activation)
        self.log_sigma = nn.Parameter(torch.zeros(n_tasks))

    def forward(self, Z):
        mean = self.ffn(Z)
        return torch.stack((mean, self.log_sigma.expand_as(mean)), dim=2)

    train_step = forward


def load_tobit_table(csv_path, *, expected_sha256):
    """Prepared qHTS set v2: (ids, smiles, y[N,4], censored[N,4]).

    y is the pAC50 of an Active cell (observed), the compound's floor for an Inactive cell that has
    one (censored), and NaN everywhere else (untested, no label, or Inactive without a floor: masked,
    never imputed)."""
    actual = sha256_file(csv_path)
    if actual != expected_sha256:
        raise ValueError(f"qHTS dataset hash mismatch: {actual}")
    with Path(csv_path).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    ids = [r["qhts_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("qHTS ids are not unique.")
    y = np.full((len(rows), len(QHTS_TASKS)), np.nan)
    censored = np.zeros_like(y, dtype=bool)
    for i, row in enumerate(rows):
        for j, task in enumerate(QHTS_TASKS):
            outcome = row[f"{task}_outcome"]
            if outcome == "":
                continue
            if outcome not in ("0", "1"):
                raise ValueError(f"Unexpected outcome {outcome!r} for {row['qhts_id']}")
            if outcome == "1":
                if row[f"{task}_pAC50"] == "":
                    raise ValueError(f"Active cell without pAC50: {row['qhts_id']} {task}")
                y[i, j] = float(row[f"{task}_pAC50"])
            elif row[f"{task}_floor_pAC50"] != "":
                y[i, j] = float(row[f"{task}_floor_pAC50"])
                censored[i, j] = True
    if not np.isfinite(y).any(axis=1).all():
        raise ValueError("A qHTS compound has no usable target.")
    return ids, [r["smiles"] for r in rows], y, censored


def fit_standardizer(y, censored, train_idx):
    """Per-task mean and standard deviation of the train-partition observed (active) values."""
    stats = {}
    for j, task in enumerate(QHTS_TASKS):
        v = y[train_idx, j][np.isfinite(y[train_idx, j]) & ~censored[train_idx, j]]
        if v.size < 2 or float(v.std()) <= 0.0:
            raise ValueError(f"{task} has too few observed train values to standardize.")
        stats[task] = {"mean": float(v.mean()), "std": float(v.std())}
    return stats


def standardize(y, stats):
    z = np.array(y, dtype=float)
    for j, task in enumerate(QHTS_TASKS):
        z[:, j] = (z[:, j] - stats[task]["mean"]) / stats[task]["std"]
    return z


def build_tobit_model(config):
    """Encoder of `config` (identical construction to build_qhts_model) + Tobit regression head."""
    message_passing = cnn.BondMessagePassing(**encoder_hyper_parameters(config))
    aggregation = cnn.NormAggregation(norm=config.aggregation_norm)
    predictor = TobitFFN(
        n_tasks=len(QHTS_TASKS),
        input_dim=config.message_hidden_dim,
        hidden_dim=config.ffn_hidden_dim,
        n_layers=config.ffn_num_layers,
        dropout=config.dropout,
        activation=config.activation,
    )
    return models.MPNN(
        message_passing=message_passing,
        agg=aggregation,
        predictor=predictor,
        batch_norm=config.batch_norm,
        warmup_epochs=config.warmup_epochs,
        init_lr=config.initial_lr,
        max_lr=config.max_lr,
        final_lr=config.final_lr,
    )


def prepare_tobit_stage(*, table, config, seed, output_dir, validation_assignments=None):
    """Build model and loaders; constructs no Trainer and fits nothing."""
    from cyp002_train import _configure_determinism

    ids, smiles, y, censored = table
    out = Path(output_dir)
    if out.exists():
        raise ValueError(f"Refusing to overwrite qHTS stage output: {out}")
    _configure_determinism(seed)
    assignments = validation_assignments or validation_split(ids, smiles)
    train_idx = [i for i, n in enumerate(ids) if assignments[n]["partition"] == "train"]
    val_idx = [i for i, n in enumerate(ids) if assignments[n]["partition"] == "validation"]
    if not train_idx or not val_idx:
        raise ValueError("Empty qHTS train or validation partition.")
    counts_by_task = {}
    for j, task in enumerate(QHTS_TASKS):
        for name, idx in (("train", train_idx), ("validation", val_idx)):
            col, cen = y[idx, j], censored[idx, j]
            n_obs, n_cen = int((np.isfinite(col) & ~cen).sum()), int(cen.sum())
            if n_obs == 0 or n_cen == 0:
                raise ValueError(f"{task} lacks observed or censored cells in {name}.")
            counts_by_task.setdefault(task, {})[name] = {"observed": n_obs, "censored": n_cen}
    stats = fit_standardizer(y, censored, train_idx)
    z = standardize(y, stats)
    featurizer = featurizers.SimpleMoleculeMolGraphFeaturizer()

    def dataset(idx):
        points = [data.MoleculeDatapoint.from_smi(smiles[i], z[i], lt_mask=censored[i]) for i in idx]
        return data.MoleculeDataset(points, featurizer)

    train_loader = data.build_dataloader(dataset(train_idx), batch_size=config.batch_size,
                                         num_workers=0, seed=seed, shuffle=True)
    val_loader = data.build_dataloader(dataset(val_idx), batch_size=config.batch_size,
                                       num_workers=0, shuffle=False)
    model = build_tobit_model(config)
    return {"model": model, "train_loader": train_loader, "validation_loader": val_loader,
            "validation_targets": z[val_idx], "validation_censored": censored[val_idx],
            "standardization": stats, "config": config, "seed": seed, "output_dir": out,
            "counts": {"train": len(train_idx), "validation": len(val_idx)},
            "cells_per_task": counts_by_task, "assignments": assignments, "ids": ids}


def tobit_nll_per_task(mean, log_sigma, targets, censored):
    """Mean Tobit NLL per task over labeled cells (observed or censored), then the macro mean."""
    mean = torch.as_tensor(np.asarray(mean), dtype=torch.float64)
    t = torch.as_tensor(np.asarray(targets), dtype=torch.float64)
    cen = torch.as_tensor(np.asarray(censored), dtype=torch.bool)
    ls = torch.as_tensor(np.asarray(log_sigma), dtype=torch.float64).view(1, -1)
    labeled = torch.isfinite(t)
    loss = tobit_unreduced(mean, ls.expand_as(mean), torch.nan_to_num(t, nan=0.0), cen)
    per_task = []
    for j in range(t.shape[1]):
        if not bool(labeled[:, j].any()):
            raise ValueError(f"No validation labels for task {j}.")
        per_task.append(float(loss[labeled[:, j], j].mean()))
    return float(np.mean(per_task)), per_task


def _make_callback(prepared, pl):
    class SelectBest(pl.Callback):
        """After every epoch: macro validation Tobit NLL; keep the encoder of the lowest (earliest tie)."""

        def __init__(self):
            self.history, self.best, self.best_state = [], None, None

        def on_validation_epoch_end(self, trainer, module):
            if trainer.sanity_checking:
                return
            module.eval()
            outputs = []
            with torch.no_grad():
                for batch in prepared["validation_loader"]:
                    bmg, V_d, X_d = batch[0], batch[1], batch[2]
                    bmg.to(module.device)  # in place in chemprop
                    outputs.append(module(bmg, V_d, X_d).detach().cpu())
            preds = torch.cat(outputs).numpy()
            macro, per_task = tobit_nll_per_task(
                preds[..., 0], preds[0, :, 1], prepared["validation_targets"], prepared["validation_censored"])
            epoch = int(trainer.current_epoch)
            sigma = [float(v) for v in np.exp(preds[0, :, 1])]
            self.history.append({"epoch": epoch, "macro_val_tobit_nll": macro,
                                 "per_task_val_tobit_nll": per_task, "sigma_standardized": sigma})
            if self.best is None or macro < self.best["macro_val_tobit_nll"]:
                self.best = self.history[-1]
                self.best_state = copy.deepcopy(
                    {k: v.detach().cpu() for k, v in module.message_passing.state_dict().items()})
            module.train()

    return SelectBest()


def fit_tobit_stage(prepared, *, epochs, dataset_sha256, arm, authorize_training=False, accelerator="auto"):
    """Train, select the epoch of lowest macro validation Tobit NLL, write the encoder file and record."""
    if authorize_training is not True:
        raise RuntimeError("qHTS stage training is not authorized.")
    import lightning.pytorch as pl

    out = prepared["output_dir"]
    callback = _make_callback(prepared, pl)
    trainer = pl.Trainer(
        accelerator=accelerator, devices=1, max_epochs=int(epochs), callbacks=[callback],
        enable_checkpointing=False, num_sanity_val_steps=0, check_val_every_n_epoch=1,
        deterministic=True, logger=False, enable_progress_bar=False, default_root_dir=out,
    )
    trainer.fit(prepared["model"], train_dataloaders=prepared["train_loader"],
                val_dataloaders=prepared["validation_loader"])
    if len(callback.history) != int(epochs) or callback.best_state is None:
        raise ValueError("qHTS stage did not record every epoch.")
    out.mkdir(parents=True)
    config = prepared["config"]
    provenance = {
        "decision": "D036", "arm": arm, "seed": prepared["seed"], "epochs": int(epochs),
        "selected_epoch": callback.best["epoch"],
        "selected_macro_val_tobit_nll": callback.best["macro_val_tobit_nll"],
        "sigma_standardized_at_selected_epoch": callback.best["sigma_standardized"],
        "dataset_sha256": dataset_sha256, "counts": prepared["counts"], "tasks": list(QHTS_TASKS),
        "loss": "Tobit censored regression on standardized pAC50, learned sigma per assay",
        "loss_form": "tobit", "standardization": prepared["standardization"],
        "cells_per_task": prepared["cells_per_task"], "config_name": config.name,
    }
    encoder_path = out / "qhts_encoder.pt"
    with encoder_path.open("xb") as handle:
        torch.save({"state_dict": callback.best_state, "hyper_parameters": encoder_hyper_parameters(config),
                    "provenance": provenance}, handle)
    record = {**provenance, "encoder_path": str(encoder_path), "encoder_sha256": sha256_file(encoder_path),
              "history": callback.history}
    with (out / "qhts_stage_record.json").open("x") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    with (out / "validation_split.csv").open("x", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["qhts_id", "cluster_id", "partition"])
        for name in sorted(prepared["assignments"]):
            a = prepared["assignments"][name]
            writer.writerow([name, a["cluster_id"], a["partition"]])
    return record
