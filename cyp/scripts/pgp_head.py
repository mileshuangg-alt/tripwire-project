"""Single-output Chemprop-style head on frozen encoder embeddings (D056 challenger, arm D).

The D055 head (`sub_head.fit_shared_head`: Dropout -> Linear(d, hidden) -> ReLU -> Dropout ->
Linear(hidden, outputs), masked BCE, Adam, Noam-shaped schedule, inner-validation early stopping on AUPRC)
is reused unchanged so that `sub_head.py`, hashed under D055, is not touched. P-gp has one label, so the
label matrix is padded to the head's four outputs with three permanently masked (missing) columns. Masked
columns carry no loss and no gradient into the shared hidden layer, so the live output is trained exactly as
a one-output head would be; only the unused output weights are extra. Early stopping is AUPRC on the one live
column (the macro over defined columns is that column alone). Output: the live column's probabilities.
"""
from __future__ import annotations

import numpy as np

import sub_head as sh


def _pad(y) -> np.ndarray:
    y = np.asarray(y, dtype=np.float64).reshape(-1)
    out = np.full((len(y), sh.N_OUT), np.nan)
    out[:, 0] = y
    return out


def fit_pgp_head(x_fit, y_fit, x_inner, y_inner, cfg: dict, seed: int, n_threads=None) -> dict:
    """Fit the head. y arrays are length-n vectors of 0/1. predict(features) -> (n,) probabilities."""
    fitted = sh.fit_shared_head(x_fit, _pad(y_fit), x_inner, _pad(y_inner), cfg, seed, n_threads)
    inner = fitted["predict"]

    def predict(features):
        return inner(features)[:, 0]

    return {"predict": predict, "best_epoch": fitted["best_epoch"], "epochs_run": fitted["epochs_run"],
            "stop_metric": fitted["stop_metric"]}
