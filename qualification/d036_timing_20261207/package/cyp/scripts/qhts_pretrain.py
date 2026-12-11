"""D036 stage 1: qHTS CYP-panel pretraining of the Chemprop D-MPNN encoder (opt-in).

Nothing here runs unless called explicitly; fitting needs authorize_training=True. With no
qHTS encoder passed to the T121 builders or the C0 cell runner, every existing path is unchanged.

Stage 1 trains the encoder of one arm's architecture (updated-T121 or C0, the same
BondMessagePassing / Norm aggregation / FFN construction as build_cyp002_model) as a four-task
masked binary classifier on the prepared qHTS set (one head output per assay, never mixed into
the curated pIC50 labels). Only the message-passing encoder is carried forward: the pretraining
head, aggregation, batch norm, optimizer and scheduler are discarded. The consuming stage builds
its own fresh head and a fresh optimizer and scheduler, and every weight stays trainable.

Frozen constants live in cyp/artifacts/d036_qhts/qhts_pretrain_config.json (pinned by SHA-256 at
GO), not in this code.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

QHTS_TASKS = ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4")  # same isoform order as the curated tasks
ENCODER_FILE_KEYS = {"state_dict", "hyper_parameters", "provenance"}


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_qhts_table(csv_path, *, expected_sha256):
    """Read the prepared qHTS set: (ids, smiles, targets[N,4] with NaN where unlabeled)."""
    import numpy as np

    actual = sha256_file(csv_path)
    if actual != expected_sha256:
        raise ValueError(f"qHTS dataset hash mismatch: {actual}")
    with Path(csv_path).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    ids = [r["qhts_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("qHTS ids are not unique.")
    y = np.full((len(rows), len(QHTS_TASKS)), np.nan)
    for i, row in enumerate(rows):
        for j, task in enumerate(QHTS_TASKS):
            value = row[f"{task}_outcome"]
            if value != "":
                if value not in ("0", "1"):
                    raise ValueError(f"Unexpected outcome {value!r} for {row['qhts_id']}")
                y[i, j] = float(value)
    if not np.isfinite(y).any(axis=1).all():
        raise ValueError("A qHTS compound has no label.")
    return ids, [r["smiles"] for r in rows], y


def arm_config(arm, seed, *, proposal_path=None):
    """Architecture and schedule of the consuming arm: 't121' (updated-T121 recipe) or 'c0'."""
    from cyp007_infrastructure import c0_for_d007, config_from_trial

    if arm == "c0":
        return c0_for_d007(seed)
    if arm == "t121":
        proposal = json.loads(Path(proposal_path).read_text())
        if proposal.get("trial_index") != 121:
            raise ValueError("Expected the actual trial_121 proposal.")
        return config_from_trial(name="D007-T121", sampled=proposal["sampled_config"], seed=seed)
    raise ValueError(f"Unknown arm: {arm}")


def encoder_hyper_parameters(config):
    return {"d_h": config.message_hidden_dim, "depth": config.message_passing_depth,
            "dropout": config.dropout, "activation": config.activation}


def build_qhts_model(config):
    """Encoder of `config` (identical construction to build_cyp002_model) + 4-task BCE head."""
    from chemprop import models, nn

    message_passing = nn.BondMessagePassing(**encoder_hyper_parameters(config))
    aggregation = nn.NormAggregation(norm=config.aggregation_norm)
    predictor = nn.BinaryClassificationFFN(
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


def validation_split(ids, smiles):
    """Whole-Butina-cluster ~10% validation split, the screening-stage method and seed."""
    from t121_screen_stage import screening_split

    return screening_split(ids, smiles)


def prepare_qhts_stage(*, table, config, seed, output_dir, validation_assignments=None):
    """Build model and loaders; constructs no Trainer and fits nothing."""
    import numpy as np
    from chemprop import data, featurizers
    from cyp002_train import _configure_determinism

    ids, smiles, y = table
    out = Path(output_dir)
    if out.exists():
        raise ValueError(f"Refusing to overwrite qHTS stage output: {out}")
    _configure_determinism(seed)
    assignments = validation_assignments or validation_split(ids, smiles)
    train_idx = [i for i, n in enumerate(ids) if assignments[n]["partition"] == "train"]
    val_idx = [i for i, n in enumerate(ids) if assignments[n]["partition"] == "validation"]
    if not train_idx or not val_idx:
        raise ValueError("Empty qHTS train or validation partition.")
    for j, task in enumerate(QHTS_TASKS):
        for name, idx in (("train", train_idx), ("validation", val_idx)):
            col = y[idx, j]
            col = col[np.isfinite(col)]
            if col.size == 0 or len(set(col.tolist())) < 2:
                raise ValueError(f"{task} has fewer than two classes in {name}.")
    featurizer = featurizers.SimpleMoleculeMolGraphFeaturizer()

    def dataset(idx):
        points = [data.MoleculeDatapoint.from_smi(smiles[i], y[i]) for i in idx]
        return data.MoleculeDataset(points, featurizer)

    train_loader = data.build_dataloader(dataset(train_idx), batch_size=config.batch_size,
                                         num_workers=0, seed=seed, shuffle=True)
    val_loader = data.build_dataloader(dataset(val_idx), batch_size=config.batch_size,
                                       num_workers=0, shuffle=False)
    model = build_qhts_model(config)
    return {"model": model, "train_loader": train_loader, "validation_loader": val_loader,
            "validation_targets": y[val_idx], "config": config, "seed": seed, "output_dir": out,
            "counts": {"train": len(train_idx), "validation": len(val_idx)},
            "assignments": assignments, "ids": ids}


def masked_bce_per_task(probabilities, targets):
    """Mean binary cross-entropy per task over observed labels, then the macro mean."""
    import numpy as np

    p = np.clip(np.asarray(probabilities, dtype=np.float64), 1e-7, 1 - 1e-7)
    t = np.asarray(targets, dtype=np.float64)
    per_task = []
    for j in range(t.shape[1]):
        observed = np.isfinite(t[:, j])
        if not observed.any():
            raise ValueError(f"No validation labels for task {j}.")
        y, q = t[observed, j], p[observed, j]
        per_task.append(float(-np.mean(y * np.log(q) + (1 - y) * np.log(1 - q))))
    return float(np.mean(per_task)), per_task


def _make_callback(prepared, pl):
    import copy
    import torch

    class SelectBest(pl.Callback):
        """After every epoch: macro validation BCE; keep the encoder of the lowest (earliest tie)."""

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
            probabilities = torch.cat(outputs).numpy().reshape(len(prepared["validation_targets"]), -1)
            macro, per_task = masked_bce_per_task(probabilities, prepared["validation_targets"])
            epoch = int(trainer.current_epoch)
            self.history.append({"epoch": epoch, "macro_val_bce": macro, "per_task_val_bce": per_task})
            if self.best is None or macro < self.best["macro_val_bce"]:
                self.best = self.history[-1]
                self.best_state = copy.deepcopy(
                    {k: v.detach().cpu() for k, v in module.message_passing.state_dict().items()})
            module.train()

    return SelectBest()


def fit_qhts_stage(prepared, *, epochs, dataset_sha256, arm, authorize_training=False, accelerator="auto"):
    """Train, select the epoch of lowest macro validation BCE, write the encoder file and record."""
    if authorize_training is not True:
        raise RuntimeError("qHTS stage training is not authorized.")
    import lightning.pytorch as pl
    import torch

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
        "selected_epoch": callback.best["epoch"], "selected_macro_val_bce": callback.best["macro_val_bce"],
        "dataset_sha256": dataset_sha256, "counts": prepared["counts"], "tasks": list(QHTS_TASKS),
        "loss": "masked BCE, one output per assay", "config_name": config.name,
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


class QhtsEncoder:
    """A verified stage-1 encoder file."""

    def __init__(self, path, sha256, state_dict, hyper_parameters, provenance):
        self.path, self.sha256 = str(path), sha256
        self.state_dict, self.hyper_parameters, self.provenance = state_dict, hyper_parameters, provenance

    @classmethod
    def load(cls, path, *, expected_sha256):
        import torch

        actual = sha256_file(path)
        if actual != expected_sha256:
            raise ValueError(f"qHTS encoder hash mismatch: {actual}")
        blob = torch.load(path, weights_only=True, map_location="cpu")
        if set(blob) != ENCODER_FILE_KEYS:
            raise ValueError(f"Unexpected qHTS encoder keys: {sorted(blob)}")
        return cls(path, actual, blob["state_dict"], blob["hyper_parameters"], blob["provenance"])

    def report(self):
        return {"decision": "D036", "encoder_path": self.path, "encoder_sha256": self.sha256,
                "seed": self.provenance["seed"], "arm": self.provenance["arm"],
                "selected_epoch": self.provenance["selected_epoch"]}


def apply_qhts_encoder(model, encoder, config):
    """Load the qHTS encoder into an unfitted model's message passing. Strict; all weights stay trainable.

    Checks the encoder's shape against the model's own configuration so an encoder built for the
    other arm cannot be loaded silently. The head, aggregation, optimizer and scheduler are untouched.
    """
    if getattr(model, "_trainer", None) is not None:
        raise ValueError("The qHTS encoder can only be applied to an unfitted model.")
    if encoder.hyper_parameters != encoder_hyper_parameters(config):
        raise ValueError("qHTS encoder architecture differs from the consuming configuration.")
    model.message_passing.load_state_dict(encoder.state_dict, strict=True)
    if not all(p.requires_grad for p in model.message_passing.parameters()):
        raise ValueError("Encoder parameters must remain trainable (unfrozen fine-tune).")
    return encoder.report()
