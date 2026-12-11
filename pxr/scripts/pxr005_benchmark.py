"""Tripwire PXR-005 interactive per-unit timing and wall-time extrapolation (D037).

Authorizes no run by itself, and must be run interactively by the user, never through Slurm.
Times a few real epochs of the select stage (D014 train, with the validation pass) and of the
final stage (all labelled TRAIN rows), on real data and the pinned CheMeleon weights, then
extrapolates one production job (select + final for one seed, worst case MAX_EPOCHS each) and
the three-seed total against a requested wall time. Nothing is saved except the timing JSON.

Usage (repository root, run by the user, interactive session on the intended hardware):
    python -I pxr/scripts/pxr005_benchmark.py --accelerator cpu --epochs 3 \
        --requested-wall-hours 2 --safety-factor 2 --out timing.json
"""
from __future__ import annotations

import argparse
import json
import platform
import statistics
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pxr.scripts import pxr004_train as p4  # noqa: E402
from pxr.scripts import pxr005_data as d  # noqa: E402
from pxr.scripts import pxr005_train as t  # noqa: E402


def extrapolate(select_epoch_s: float, final_epoch_s: float, n_seeds: int, max_epochs: int,
                requested_wall_hours: float, safety_factor: float, overhead_s: float = 120.0) -> dict:
    """Worst case: every select run goes to max_epochs and every final refit uses max_epochs."""
    if min(select_epoch_s, final_epoch_s) <= 0 or requested_wall_hours <= 0 or safety_factor < 1:
        raise ValueError("timings and wall time must be positive and the safety factor at least 1")
    per_job_s = (select_epoch_s + final_epoch_s) * max_epochs + overhead_s
    per_job_h = per_job_s / 3600.0
    return {
        "per_seed_job_worst_case_h": per_job_h,
        "per_seed_job_with_safety_h": per_job_h * safety_factor,
        "total_worst_case_h": per_job_h * n_seeds,
        "total_with_safety_h": per_job_h * n_seeds * safety_factor,
        "requested_wall_hours_per_job": requested_wall_hours,
        "fits_per_job": per_job_h * safety_factor <= requested_wall_hours,
        "assumptions": f"{n_seeds} seeds, {max_epochs} epochs for select and for final, {overhead_s:.0f} s fixed overhead per job",
    }


def _timed_epochs(model, train_loader, val_loader, accelerator: str, epochs: int) -> list[float]:
    """Wall seconds per epoch, training plus (select stage) the validation pass."""
    from lightning.pytorch.callbacks import Callback

    stamps: list[float] = []

    class Wall(Callback):
        def on_train_epoch_start(self, trainer, pl_module):
            self.t0 = time.perf_counter()

        def on_validation_epoch_end(self, trainer, pl_module):
            if val_loader is not None and not getattr(trainer, "sanity_checking", False):
                stamps.append(time.perf_counter() - self.t0)

        def on_train_epoch_end(self, trainer, pl_module):
            if val_loader is None:
                stamps.append(time.perf_counter() - self.t0)

    trainer = t._trainer(accelerator, [Wall()], max_epochs=epochs)
    trainer.fit(model, train_dataloaders=train_loader, val_dataloaders=val_loader)
    return stamps


def run(accelerator: str, epochs: int, requested_wall_hours: float, safety_factor: float) -> dict:
    import torch
    from lightning import pytorch as pl

    foundation = t._load_foundation()
    framed = d.attach_split(d.load_train()[0])
    train, val = d.selection_frames(framed)
    result = {"host": platform.node(), "accelerator": accelerator, "versions": t._versions(),
              "epochs_timed_per_stage": epochs, "n_cores": torch.get_num_threads()}

    for stage in ("select", "final"):
        pl.seed_everything(t.SEEDS[0], workers=True)
        if stage == "select":
            sets = d.build_datasets(train, val)
            val_loader = t._make_loader(sets["validation"], False, t.SEEDS[0])
        else:
            sets = d.build_datasets(d.full_frame(framed), None)
            val_loader = None
        encoder = p4.make_encoder(foundation["hyper_parameters"], foundation["state_dict"])
        model = t.build(encoder, sets["y_scaler"], validating=(stage == "select"))
        stamps = _timed_epochs(model, t._make_loader(sets["train"], True, t.SEEDS[0]), val_loader, accelerator, epochs)
        result[stage] = {"n_train": sets["n_train"], "epoch_seconds": stamps,
                         "median_epoch_s": statistics.median(stamps), "max_epoch_s": max(stamps)}

    result["extrapolation"] = extrapolate(
        result["select"]["median_epoch_s"], result["final"]["median_epoch_s"], len(t.SEEDS),
        t.MAX_EPOCHS, requested_wall_hours, safety_factor,
    )
    result["extrapolation_using_max_epoch"] = extrapolate(
        result["select"]["max_epoch_s"], result["final"]["max_epoch_s"], len(t.SEEDS),
        t.MAX_EPOCHS, requested_wall_hours, safety_factor,
    )
    return result


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--accelerator", required=True, choices=["cpu", "gpu", "mps"])
    p.add_argument("--epochs", type=int, default=3)
    p.add_argument("--requested-wall-hours", required=True, type=float)
    p.add_argument("--safety-factor", type=float, default=2.0)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    if a.out.exists():
        raise RuntimeError(f"{a.out} exists; refusing to overwrite")
    result = run(a.accelerator, a.epochs, a.requested_wall_hours, a.safety_factor)
    a.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result["extrapolation"], indent=2))


if __name__ == "__main__":
    main()
