"""Tripwire PXR-005 two-head CheMeleon trainer (D037). Authorizes no run by itself.

CheMeleon encoder (fully fine-tuned) + fresh FFN with two heads, pEC50 and Emax (log2FC).
Settings are those of the PXR-004 direct arm (D020), frozen in ``pxr005_config.json``.

Modes
  select : train on the D014 train partition, validate on the D014 validation partition,
           early-stop and keep the checkpoint on the macro-normalized validation MAE
           (mean over heads of MAE / training SD). The only internal performance estimate.
  final  : refit on every labelled TRAIN row for a fixed number of epochs taken from the select
           runs; no validation labels exist, no checkpoint selection. Same LR schedule as select.
  predict: ensemble-mean pEC50 and Emax for the 513 TEST_BLINDED structures (no labels read),
           with molar EC50 derived as 10**(9 - pEC50) nM.
The consumed D014 holdout partition and the unblinded test labels are never loaded.
"""
from __future__ import annotations

import argparse
import json
import platform
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pxr.scripts import pxr004_train as p4  # noqa: E402  (checkpoint loading, encoder, metrics helpers)
from pxr.scripts import pxr005_data as d  # noqa: E402

T = d.CONFIG["training"]
BATCH_SIZE, MAX_EPOCHS, PATIENCE, MIN_DELTA = T["batch_size"], T["max_epochs"], T["patience"], T["min_delta"]
LR = T["lr"]
FFN = T["ffn"]
MONITOR = T["selection_monitor"]
SEEDS = list(d.CONFIG["seeds"])


# ------------------------------------------------------------------------------ metrics
def head_metrics(preds: np.ndarray, targets: np.ndarray) -> dict:
    """MAE, RMSE, Spearman per head in original units. Inputs are (n, 2), finite targets."""
    preds = np.asarray(preds, dtype=np.float64)
    targets = np.asarray(targets, dtype=np.float64)
    if preds.shape != targets.shape or preds.ndim != 2 or preds.shape[1] != len(d.TASKS):
        raise ValueError(f"expected two aligned (n, {len(d.TASKS)}) arrays; got {preds.shape} and {targets.shape}")
    if not np.isfinite(targets).all():
        raise ValueError("validation targets must be finite")
    out = {}
    for j, name in enumerate(d.TASKS):
        err = preds[:, j] - targets[:, j]
        out[name] = {
            "mae": float(np.mean(np.abs(err))),
            "rmse": float(np.sqrt(np.mean(err ** 2))),
            "spearman": p4._spearman(preds[:, j], targets[:, j]),
        }
    return out


def macro_nmae(per_head: dict, train_sd: np.ndarray) -> float:
    """Selection signal: mean over heads of validation MAE divided by that head's training SD."""
    return float(np.mean([per_head[t]["mae"] / float(train_sd[j]) for j, t in enumerate(d.TASKS)]))


def ec50_nM(pec50) -> np.ndarray:
    """Molar EC50 derived from pEC50 (-log10 M): EC50[nM] = 10**(9 - pEC50)."""
    return np.power(10.0, 9.0 - np.asarray(pec50, dtype=np.float64))


def choose_final_epochs(best_epochs: list[int]) -> int:
    """Epochs for the final refit: rounded median of (best_epoch + 1) over the select seeds."""
    if not best_epochs:
        raise ValueError("no select runs")
    return int(round(statistics.median(e + 1 for e in best_epochs)))


# --------------------------------------------------------------------------------- model
def build(encoder, y_scaler, validating: bool):
    """Encoder + fresh two-head FFN; ``validating`` adds the select-mode validation hooks."""
    import torch
    from chemprop import models, nn

    predictor = nn.RegressionFFN(
        n_tasks=len(d.TASKS), input_dim=encoder.output_dim, hidden_dim=FFN["hidden"], n_layers=FFN["layers"],
        dropout=FFN["dropout"], activation="relu", criterion=nn.MSE(),
        output_transform=nn.transforms.UnscaleTransform.from_standard_scaler(y_scaler),
    )
    common = dict(
        message_passing=encoder, agg=nn.MeanAggregation(), predictor=predictor, batch_norm=False,
        warmup_epochs=LR["warmup_epochs"], init_lr=LR["initial"], max_lr=LR["max"], final_lr=LR["final"],
    )
    if not validating:
        return models.MPNN(**common)  # plain class: reloadable with MPNN.load_from_checkpoint

    mean = np.asarray(y_scaler.mean_, dtype=np.float64)
    scale = np.asarray(y_scaler.scale_, dtype=np.float64)

    class _Select(models.MPNN):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.history: list[dict] = []
            self.epoch_predictions: list[np.ndarray] = []
            self._p: list = []
            self._t: list = []

        def on_validation_epoch_start(self):
            self._p, self._t = [], []

        def validation_step(self, batch, batch_idx: int = 0):
            # Chemprop's validation pass leaves the output transform off: predictions are
            # standardized; targets are original units. Un-scale here, as in PXR-002/004.
            bmg, V_d, X_d, targets, *_ = batch
            preds = self(bmg, V_d, X_d)
            if self.predictor.n_targets > 1:
                preds = preds[..., 0]
            self._p.append(preds.detach().cpu().double() * torch.from_numpy(scale) + torch.from_numpy(mean))
            self._t.append(targets.detach().cpu().double())

        def on_validation_epoch_end(self):
            if getattr(self.trainer, "sanity_checking", False):
                return
            preds = torch.cat(self._p).numpy()
            heads = head_metrics(preds, torch.cat(self._t).numpy())
            score = macro_nmae(heads, scale)
            self.history.append({"epoch": int(self.current_epoch), "macro_nmae": score, "heads": heads})
            self.epoch_predictions.append(preds)
            self.log(MONITOR, torch.tensor(score, device=self.device), prog_bar=True)

    return _Select(**common)


def _stop_at(epochs: int):
    from lightning.pytorch.callbacks import Callback

    class StopAtEpoch(Callback):
        """Stops after ``epochs`` epochs while the LR schedule stays that of MAX_EPOCHS."""

        def on_train_epoch_end(self, trainer, pl_module):
            if trainer.current_epoch + 1 >= epochs:
                trainer.should_stop = True

    return StopAtEpoch()


def _trainer(accelerator: str, callbacks: list, max_epochs: int = MAX_EPOCHS):
    from lightning import pytorch as pl

    return pl.Trainer(accelerator=accelerator, devices=1, deterministic=True, max_epochs=max_epochs,
                      logger=False, enable_progress_bar=True, enable_checkpointing=False, callbacks=callbacks)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _prepare(out_dir: Path) -> Path:
    out_dir = Path(out_dir)
    if (out_dir / "metrics.json").exists() or (out_dir / "final_manifest.json").exists():
        raise RuntimeError(f"{out_dir} already holds a result; refusing to overwrite")
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _versions() -> dict:
    import chemprop
    import torch

    return {"chemprop": chemprop.__version__, "torch": torch.__version__, "python": platform.python_version()}


def _load_foundation(root: Path | None = None) -> dict:
    path = (root or REPO_ROOT) / d.CONFIG["inputs"]["weights"]
    foundation = p4.load_foundation(path)
    if foundation["sha256"] != d.CONFIG["inputs"]["weights_sha256"]:
        raise RuntimeError("CheMeleon weights do not match the pinned hash")
    return foundation


def _make_loader(dataset, shuffle: bool, seed: int):
    from chemprop import data

    # Chemprop drops a final batch of size 1 unless told otherwise; evaluation loaders must never
    # lose a molecule (513 test structures = 8 * 64 + 1).
    return data.build_dataloader(dataset, batch_size=BATCH_SIZE, num_workers=0, seed=seed, shuffle=shuffle,
                                 drop_last=None if shuffle else False)


# ------------------------------------------------------------------------------ select
def run_select(seed: int, out_dir: Path, accelerator: str) -> dict:
    import torch
    from lightning import pytorch as pl
    from lightning.pytorch.callbacks import EarlyStopping, ModelCheckpoint

    out_dir = _prepare(out_dir)
    framed = d.attach_split(d.load_train()[0])
    train, val = d.selection_frames(framed)
    sets = d.build_datasets(train, val)
    foundation = _load_foundation()

    pl.seed_everything(seed, workers=True)
    torch.use_deterministic_algorithms(True)
    encoder = p4.make_encoder(foundation["hyper_parameters"], foundation["state_dict"])
    model = build(encoder, sets["y_scaler"], validating=True)
    checkpoint = ModelCheckpoint(dirpath=out_dir, filename="best", monitor=MONITOR, mode="min",
                                 save_top_k=1, auto_insert_metric_name=False)
    stopping = EarlyStopping(monitor=MONITOR, mode="min", patience=PATIENCE, min_delta=MIN_DELTA)
    trainer = pl.Trainer(accelerator=accelerator, devices=1, deterministic=True, max_epochs=MAX_EPOCHS,
                         logger=False, enable_progress_bar=True, callbacks=[checkpoint, stopping])
    manifest = {
        "session": d.CONFIG["session"], "decision": d.CONFIG["decision"], "mode": "select", "seed": seed,
        "n_train": len(train), "n_validation": len(val), "config_sha256": d.sha256(d.CONFIG_PATH),
        "scaler_mean": sets["y_scaler"].mean_.tolist(), "scaler_scale": sets["y_scaler"].scale_.tolist(),
        "weights_sha256": foundation["sha256"], "versions": _versions(), "host": platform.node(),
        "accelerator": accelerator, "start_utc": utc_now(), "test_or_holdout_labels_used": False,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    trainer.fit(model, train_dataloaders=_make_loader(sets["train"], True, seed),
                val_dataloaders=_make_loader(sets["validation"], False, seed))

    history = model.history
    best_i = min(range(len(history)), key=lambda i: history[i]["macro_nmae"])
    best = history[best_i]
    if abs(float(checkpoint.best_model_score) - best["macro_nmae"]) > 1e-5:
        raise RuntimeError("checkpoint best score disagrees with the recorded validation history")
    preds = model.epoch_predictions[best_i]
    pd.DataFrame({
        "row_id": val["row_id"], "pEC50_true": val[d.PRIMARY], "pEC50_pred": preds[:, 0],
        "Emax_true": val[d.SECOND], "Emax_pred": preds[:, 1],
    }).to_csv(out_dir / "validation_predictions_best.csv", index=False)
    metrics = {
        "mode": "select", "seed": seed, "best_epoch": best["epoch"], "best_macro_nmae": best["macro_nmae"],
        "best_heads": best["heads"], "epochs_run": len(history), "validation_history": history,
        "best_checkpoint_sha256": d.sha256(out_dir / "best.ckpt"),
        "predictions_sha256": d.sha256(out_dir / "validation_predictions_best.csv"), "end_utc": utc_now(),
    }
    (out_dir / "metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    return metrics


# ------------------------------------------------------------------------------- final
def run_final(seed: int, epochs: int, out_dir: Path, accelerator: str) -> dict:
    import torch
    from lightning import pytorch as pl

    if not 1 <= epochs <= MAX_EPOCHS:
        raise ValueError(f"epochs must be in 1..{MAX_EPOCHS}")
    out_dir = _prepare(out_dir)
    frame = d.full_frame(d.attach_split(d.load_train()[0]))
    sets = d.build_datasets(frame, None)
    foundation = _load_foundation()

    pl.seed_everything(seed, workers=True)
    torch.use_deterministic_algorithms(True)
    encoder = p4.make_encoder(foundation["hyper_parameters"], foundation["state_dict"])
    model = build(encoder, sets["y_scaler"], validating=False)
    trainer = _trainer(accelerator, [_stop_at(epochs)])
    manifest = {
        "session": d.CONFIG["session"], "decision": d.CONFIG["decision"], "mode": "final", "seed": seed,
        "epochs": epochs, "n_train": len(frame), "config_sha256": d.sha256(d.CONFIG_PATH),
        "scaler_mean": sets["y_scaler"].mean_.tolist(), "scaler_scale": sets["y_scaler"].scale_.tolist(),
        "weights_sha256": foundation["sha256"], "versions": _versions(), "host": platform.node(),
        "accelerator": accelerator, "start_utc": utc_now(), "test_or_holdout_labels_used": False,
        "note": "refit on all labelled TRAIN rows; no held-out score exists for this model (D037)",
    }
    trainer.fit(model, train_dataloaders=_make_loader(sets["train"], True, seed))
    if trainer.current_epoch != epochs:
        raise RuntimeError(f"final fit ran {trainer.current_epoch} epochs; expected {epochs}")
    trainer.save_checkpoint(out_dir / "final.ckpt")
    manifest.update({"final_checkpoint_sha256": d.sha256(out_dir / "final.ckpt"), "end_utc": utc_now()})
    (out_dir / "final_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return manifest


# ----------------------------------------------------------------------------- predict
def predict_frame(checkpoint: Path, frame: pd.DataFrame) -> np.ndarray:
    """(n, 2) predictions in original units (pEC50, Emax) from a final checkpoint, on CPU."""
    import torch
    from chemprop import data, models

    model = models.MPNN.load_from_checkpoint(checkpoint, map_location="cpu")
    model.eval()
    loader = data.build_dataloader(d.frame_to_dataset(frame, with_labels=False), batch_size=BATCH_SIZE,
                                   num_workers=0, shuffle=False, drop_last=False)
    out = []
    with torch.no_grad():
        for batch in loader:
            bmg, V_d, X_d, *_ = batch
            preds = model(bmg, V_d, X_d)
            if preds.ndim == 3:
                preds = preds[..., 0]
            out.append(preds.double().numpy())
    return np.concatenate(out, axis=0)


def run_predict(checkpoints: list[Path], out_path: Path) -> pd.DataFrame:
    test = d.load_test_blinded()
    per_model = np.stack([predict_frame(c, test) for c in checkpoints])  # (models, n, 2)
    mean = per_model.mean(axis=0)
    table = pd.DataFrame({
        d.NAME: test[d.NAME], "pEC50_pred": mean[:, 0], "EC50_nM_pred": ec50_nM(mean[:, 0]),
        "Emax_log2FC_pred": mean[:, 1],
        "pEC50_model_sd": per_model[:, :, 0].std(axis=0, ddof=0),
        "Emax_model_sd": per_model[:, :, 1].std(axis=0, ddof=0),
    })
    if not np.isfinite(table.drop(columns=[d.NAME]).to_numpy()).all():
        raise RuntimeError("non-finite test prediction")
    out_path = Path(out_path)
    if out_path.exists():
        raise RuntimeError(f"{out_path} exists; refusing to overwrite")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_path, index=False)
    return table


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("select")
    s.add_argument("--seed", required=True, type=int, choices=SEEDS)
    s.add_argument("--out-dir", required=True, type=Path)
    s.add_argument("--accelerator", required=True, choices=["cpu", "gpu", "mps"])
    f = sub.add_parser("final")
    f.add_argument("--seed", required=True, type=int, choices=SEEDS)
    f.add_argument("--select-dirs", nargs="+", type=Path, help="select run dirs; epochs = rounded median(best_epoch+1)")
    f.add_argument("--epochs", type=int, help="explicit epoch count (overrides --select-dirs)")
    f.add_argument("--out-dir", required=True, type=Path)
    f.add_argument("--accelerator", required=True, choices=["cpu", "gpu", "mps"])
    q = sub.add_parser("predict")
    q.add_argument("--checkpoints", nargs="+", required=True, type=Path)
    q.add_argument("--out", required=True, type=Path)
    a = p.parse_args()

    if a.command == "select":
        run_select(a.seed, a.out_dir, a.accelerator)
    elif a.command == "final":
        if a.epochs is None:
            if not a.select_dirs:
                p.error("give --epochs or --select-dirs")
            best = [json.loads((x / "metrics.json").read_text())["best_epoch"] for x in a.select_dirs]
            a.epochs = choose_final_epochs(best)
        run_final(a.seed, a.epochs, a.out_dir, a.accelerator)
    else:
        run_predict(a.checkpoints, a.out)


if __name__ == "__main__":
    main()
