"""Logistic TDI head on frozen encoder embeddings (Tripwire-CYP-013, D038).

The head is L2-regularised logistic regression fitted by damped Newton iterations on features
standardised with the training mean and SD. It is deterministic (no random state), needs no
torch, and never touches the encoder. All hyperparameters come from the frozen config; nothing
is tuned here. Intercept is not penalised.

Optional per-sample weights (used by the "balanced" class-weight arm of the D038 head race)
multiply each row's log-loss term; the L2 penalty is unchanged. With weights omitted the fit is
identical to the original unweighted head.
"""
from __future__ import annotations

import numpy as np


class HeadError(RuntimeError):
    """A condition that stops the fit."""


def balanced_weights(labels) -> np.ndarray:
    """n / (2 * n_class) per row, so both classes carry equal total weight and the weights sum to n."""
    y = np.asarray(labels, dtype=np.float64)
    n = len(y)
    pos = float(y.sum())
    neg = n - pos
    if pos == 0 or neg == 0:
        raise HeadError("Balanced weights need both classes.")
    return np.where(y == 1.0, n / (2.0 * pos), n / (2.0 * neg))


def _objective(z, y, sw, w, b, l2) -> float:
    s = z @ w + b
    return float(np.sum(sw * (np.logaddexp(0.0, s) - y * s)) + 0.5 * l2 * float(w @ w))


def _sigmoid(s):
    return 0.5 * (1.0 + np.tanh(0.5 * s))


def fit_logistic(features, labels, l2: float, max_iter: int, tol: float, sample_weight=None) -> dict:
    x = np.asarray(features, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    if x.ndim != 2 or y.ndim != 1 or x.shape[0] != y.shape[0] or x.shape[0] == 0:
        raise HeadError(f"Bad shapes: features {x.shape}, labels {y.shape}.")
    if not np.isfinite(x).all():
        raise HeadError("Non-finite features.")
    if not set(np.unique(y)) <= {0.0, 1.0} or len(np.unique(y)) < 2:
        raise HeadError("Training labels must contain both classes and only 0/1.")
    if l2 <= 0 or max_iter < 1 or tol <= 0:
        raise HeadError("l2 and tol must be positive and max_iter at least 1.")
    n, d = x.shape
    if sample_weight is None:
        sw = np.ones(n)
    else:
        sw = np.asarray(sample_weight, dtype=np.float64)
        if sw.shape != (n,) or not np.isfinite(sw).all() or (sw <= 0).any():
            raise HeadError("sample_weight must be positive, finite and one per row.")
    mean = x.mean(axis=0)
    std = x.std(axis=0)
    std = np.where(std < 1e-12, 1.0, std)
    z = (x - mean) / std
    w = np.zeros(d)
    prevalence = float((sw * y).sum() / sw.sum())
    b = float(np.log(prevalence / (1.0 - prevalence)))
    f = _objective(z, y, sw, w, b, l2)
    converged, iterations = False, 0
    for iterations in range(1, max_iter + 1):
        p = _sigmoid(z @ w + b)
        r = sw * (p - y)
        grad = np.concatenate([z.T @ r + l2 * w, [r.sum()]])
        weight = sw * p * (1.0 - p)
        zw = z * weight[:, None]
        hess = np.empty((d + 1, d + 1))
        hess[:d, :d] = z.T @ zw + l2 * np.eye(d)
        hess[:d, d] = zw.sum(axis=0)
        hess[d, :d] = hess[:d, d]
        hess[d, d] = weight.sum()
        hess += 1e-10 * np.eye(d + 1)
        step = np.linalg.solve(hess, grad)
        t = 1.0
        while t >= 1e-10:
            w_new, b_new = w - t * step[:d], b - t * step[d]
            f_new = _objective(z, y, sw, w_new, b_new, l2)
            if f_new <= f:
                break
            t *= 0.5
        else:
            raise HeadError("Line search failed to decrease the objective.")
        change = float(np.max(np.abs(t * step)))
        w, b, f = w_new, b_new, f_new
        if change < tol:
            converged = True
            break
    return {
        "mean": mean, "std": std, "w": w, "b": float(b),
        "n_iter": iterations, "converged": converged, "objective": f,
        "n_train": int(n), "n_pos": int(y.sum()),
    }


def predict_proba(head: dict, features) -> np.ndarray:
    x = np.asarray(features, dtype=np.float64)
    if x.ndim != 2 or x.shape[1] != head["w"].shape[0]:
        raise HeadError(f"Feature shape {x.shape} does not match the head ({head['w'].shape[0]}).")
    if not np.isfinite(x).all():
        raise HeadError("Non-finite features.")
    return _sigmoid(((x - head["mean"]) / head["std"]) @ head["w"] + head["b"])
