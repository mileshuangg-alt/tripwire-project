"""Shared four-output head on frozen encoder embeddings (D052 Amendment 1, D055 arm D).

One Chemprop-style feed-forward head with four masked outputs (one per isoform). The encoder is
never touched: this module only sees the embedding matrix. Architecture (D022 head, carried over
from updated T121): Dropout -> Linear(d, hidden) -> ReLU -> Dropout -> Linear(hidden, 4), which is
Chemprop's one-hidden-layer FFN. Loss is binary cross-entropy averaged over observed (non-missing)
labels only. Adam, batch size and the Noam-shaped learning-rate schedule come from the config
(per-step: linear warmup from init to peak, then exponential decay to final). Early stopping uses an
inner validation slice (whole groups of the training compounds): macro AUPRC over the isoforms with
both classes in that slice, falling back to negative masked loss when none is defined. The best
epoch's weights are kept. Features are standardized with the training mean and SD. torch is
imported lazily; CPU only.
"""
from __future__ import annotations

import numpy as np

import tdi_data as td

N_OUT = 4


class SharedHeadError(RuntimeError):
    """A condition that stops the fit."""


REQUIRED = ("ffn_hidden_dim", "ffn_num_layers", "dropout", "batch_size", "max_epochs", "patience",
            "head_lr", "optimizer")


def validate_cfg(cfg: dict) -> dict:
    missing = [k for k in REQUIRED if k not in cfg]
    if missing:
        raise SharedHeadError(f"Shared head config is missing {missing}.")
    if int(cfg["ffn_num_layers"]) != 1:
        raise SharedHeadError("Only the one-hidden-layer FFN (ffn_num_layers = 1) is implemented.")
    if cfg["optimizer"] != "adam":
        raise SharedHeadError("Only Adam is implemented.")
    for key in ("init", "peak", "final", "warmup_epochs"):
        if key not in cfg["head_lr"]:
            raise SharedHeadError(f"head_lr is missing {key}.")
    return cfg


def noam_lr(step: int, total_steps: int, warmup_steps: int, init: float, peak: float, final: float) -> float:
    """Learning rate at a 0-based optimizer step."""
    if warmup_steps > 0 and step < warmup_steps:
        return init + (peak - init) * step / warmup_steps
    span = max(total_steps - warmup_steps, 1)
    frac = min(max((step - warmup_steps) / span, 0.0), 1.0)
    return peak * (final / peak) ** frac


def masked_bce(logits, y, mask):
    """Mean BCE-with-logits over observed entries (mask 1 = observed)."""
    import torch

    loss = torch.nn.functional.binary_cross_entropy_with_logits(logits, y, reduction="none")
    return (loss * mask).sum() / mask.sum().clamp(min=1.0)


def macro_auprc(y, p, mask) -> dict:
    """Per-isoform AUPRC where both classes are observed; plus the macro mean of the defined ones."""
    per, values = {}, []
    for j in range(N_OUT):
        obs = mask[:, j] > 0
        m = td.binary_metrics(y[obs, j].astype(int), p[obs, j]) if obs.any() else {"auprc": None}
        per[j] = m["auprc"]
        if m["auprc"] is not None:
            values.append(m["auprc"])
    return {"per": per, "macro": float(np.mean(values)) if values else None}


def _arrays(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.ndim != 2 or y.ndim != 2 or y.shape[1] != N_OUT or x.shape[0] != y.shape[0] or x.shape[0] == 0:
        raise SharedHeadError(f"Bad shapes: features {x.shape}, labels {y.shape}.")
    if not np.isfinite(x).all():
        raise SharedHeadError("Non-finite features.")
    mask = (~np.isnan(y)).astype(np.float32)
    return x, np.nan_to_num(y, nan=0.0).astype(np.float32), mask


def fit_shared_head(x_fit, y_fit, x_inner, y_inner, cfg: dict, seed: int, n_threads=None) -> dict:
    """Fit the shared head. y arrays are (n, 4) with NaN for missing labels.

    Returns {"predict": callable(features) -> (n, 4) probabilities, "best_epoch", "epochs_run",
    "stop_metric", "inner_per_isoform"}.
    """
    import torch

    validate_cfg(cfg)
    x_fit, y_fit, m_fit = _arrays(x_fit, y_fit)
    x_in, y_in, m_in = _arrays(x_inner, y_inner)
    if n_threads is not None:
        torch.set_num_threads(int(n_threads))
    mean = x_fit.mean(axis=0)
    std = x_fit.std(axis=0)
    std = np.where(std < 1e-12, 1.0, std)

    def prep(x):
        return torch.tensor(((x - mean) / std).astype(np.float32))

    xt, xi = prep(x_fit), prep(x_in)
    yt, mt = torch.tensor(y_fit), torch.tensor(m_fit)
    yi, mi = torch.tensor(y_in), torch.tensor(m_in)
    torch.manual_seed(int(seed))
    gen = torch.Generator().manual_seed(int(seed))
    d, h, drop = xt.shape[1], int(cfg["ffn_hidden_dim"]), float(cfg["dropout"])
    net = torch.nn.Sequential(
        torch.nn.Dropout(drop), torch.nn.Linear(d, h), torch.nn.ReLU(),
        torch.nn.Dropout(drop), torch.nn.Linear(h, N_OUT),
    )
    lr = cfg["head_lr"]
    opt = torch.optim.Adam(net.parameters(), lr=float(lr["init"]))
    batch = int(cfg["batch_size"])
    n = xt.shape[0]
    steps_per_epoch = max((n + batch - 1) // batch, 1)
    max_epochs = int(cfg["max_epochs"])
    total, warm = max_epochs * steps_per_epoch, int(lr["warmup_epochs"]) * steps_per_epoch
    best, best_state, best_epoch, since, step, epochs_run = None, None, 0, 0, 0, 0
    best_inner = None
    for epoch in range(1, max_epochs + 1):
        net.train()
        order = torch.randperm(n, generator=gen)
        for start in range(0, n, batch):
            idx = order[start:start + batch]
            for group in opt.param_groups:
                group["lr"] = noam_lr(step, total, warm, float(lr["init"]), float(lr["peak"]), float(lr["final"]))
            opt.zero_grad()
            loss = masked_bce(net(xt[idx]), yt[idx], mt[idx])
            loss.backward()
            opt.step()
            step += 1
        net.eval()
        with torch.no_grad():
            logits = net(xi)
            p = torch.sigmoid(logits).numpy().astype(np.float64)
            inner_loss = float(masked_bce(logits, yi, mi))
        scores = macro_auprc(y_in.astype(np.float64), p, m_in)
        score = scores["macro"] if scores["macro"] is not None else -inner_loss
        epochs_run = epoch
        if best is None or score > best:
            best, best_epoch, since, best_inner = score, epoch, 0, scores["per"]
            best_state = {k: v.detach().clone() for k, v in net.state_dict().items()}
        else:
            since += 1
            if since >= int(cfg["patience"]):
                break
    net.load_state_dict(best_state)
    net.eval()

    def predict(features):
        f = np.asarray(features, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != d:
            raise SharedHeadError(f"Feature shape {f.shape} does not match the head ({d}).")
        if not np.isfinite(f).all():
            raise SharedHeadError("Non-finite features.")
        with torch.no_grad():
            return torch.sigmoid(net(prep(f))).numpy().astype(np.float64)

    return {"predict": predict, "best_epoch": best_epoch, "epochs_run": epochs_run,
            "stop_metric": float(best), "inner_per_isoform": best_inner}
