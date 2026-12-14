"""Regression heads on frozen encoder embeddings or ECFP4 for the PPB race (D059, Tripwire-CYP-016).

The regression counterparts of the D055/D056 arms; the encoder is never touched, only the embedding matrix is seen.

  A  fit_ridge          L2 linear regression on standardized features (training mean and SD), unpenalized
                        intercept, closed form. Objective 0.5 * sum((y - b - z w)^2) + 0.5 * l2 * |w|^2, the
                        same penalty scaling as the D038 logistic head, so the D055 l2 grid carries over.
  B, C  fit_lgbm_regressor  LightGBM with objective 'regression', no early stopping, no validation data; the
                        number of trees is fixed by the frozen params, random_state is the member seed.
  D  fit_ppb_head       the D055 head recipe (Dropout -> Linear(d, hidden) -> ReLU -> Dropout -> Linear(hidden, 1),
                        Adam, Noam-shaped schedule from `sub_head`) with MSE loss on the training-standardized target.
                        Early stopping uses an inner validation slice (whole groups): lowest mean absolute error on
                        the log10 fu scale; the best epoch's weights are kept. Output is back-transformed to log10 fu.

torch and lightgbm are imported lazily. CPU only. Nothing here reads a label to choose a setting.
"""
from __future__ import annotations

import numpy as np

import sub_head as sh
import tdi_arms as ta


class PpbHeadError(RuntimeError):
    """A condition that stops the fit."""


def _check(x, y, name="features"):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.ndim != 2 or y.ndim != 1 or x.shape[0] != y.shape[0] or x.shape[0] == 0:
        raise PpbHeadError(f"Bad shapes: {name} {x.shape}, targets {y.shape}.")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise PpbHeadError("Non-finite features or targets.")
    return x, y


# ------------------------------------------------------------------------------------------- arm A
def fit_ridge(x, y, l2: float) -> dict:
    """Closed-form ridge on standardized features. Returns {"predict": callable}."""
    if not l2 > 0:
        raise PpbHeadError("l2 must be positive.")
    x, y = _check(x, y)
    mean, std = x.mean(axis=0), x.std(axis=0)
    std = np.where(std < 1e-12, 1.0, std)
    z = (x - mean) / std
    y_mean = float(y.mean())
    gram = z.T @ z + float(l2) * np.eye(z.shape[1])
    w = np.linalg.solve(gram, z.T @ (y - y_mean))
    d = x.shape[1]

    def predict(features):
        f = np.asarray(features, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != d:
            raise PpbHeadError(f"Feature shape {f.shape} does not match the fitted head ({d}).")
        if not np.isfinite(f).all():
            raise PpbHeadError("Non-finite features.")
        return y_mean + ((f - mean) / std) @ w

    return {"predict": predict}


# ---------------------------------------------------------------------------------------- arm B, C
def fit_lgbm_regressor(params: dict, x, y, seed: int, n_jobs) -> dict:
    ta.validate_spec({"kind": "lgbm_embedding", "params": params})
    if params.get("objective") != "regression":
        raise PpbHeadError("PPB LightGBM arms need objective 'regression'.")
    if n_jobs is None or int(n_jobs) < 1:
        raise PpbHeadError("LightGBM heads need an explicit positive thread count.")
    x, y = _check(x, y)
    import lightgbm as lgb

    model = lgb.LGBMRegressor(**params, random_state=int(seed), n_jobs=int(n_jobs), verbose=-1)
    model.fit(x, y)

    def predict(f):
        f = np.asarray(f, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != x.shape[1]:
            raise PpbHeadError(f"Feature shape {f.shape} does not match the fitted head ({x.shape[1]}).")
        return model.predict(f).astype(np.float64)

    return {"predict": predict, "iterations": int(params["n_estimators"])}


# ------------------------------------------------------------------------------------------ arm D
def fit_ppb_head(x_fit, y_fit, x_inner, y_inner, cfg: dict, seed: int, n_threads=None) -> dict:
    """Fit the regression head. y arrays are length-n vectors of log10 fu.

    Returns {"predict": callable(features) -> (n,) log10 fu, "best_epoch", "epochs_run", "stop_metric"}.
    """
    import torch

    sh.validate_cfg(cfg)
    x_fit, y_fit = _check(x_fit, y_fit, "fit features")
    x_in, y_in = _check(x_inner, y_inner, "inner features")
    if n_threads is not None:
        torch.set_num_threads(int(n_threads))
    mean, std = x_fit.mean(axis=0), x_fit.std(axis=0)
    std = np.where(std < 1e-12, 1.0, std)
    y_mean, y_std = float(y_fit.mean()), float(y_fit.std())
    y_std = y_std if y_std > 1e-12 else 1.0

    def prep(x):
        return torch.tensor(((x - mean) / std).astype(np.float32))

    xt, xi = prep(x_fit), prep(x_in)
    yt = torch.tensor(((y_fit - y_mean) / y_std).astype(np.float32))
    torch.manual_seed(int(seed))
    gen = torch.Generator().manual_seed(int(seed))
    d, h, drop = xt.shape[1], int(cfg["ffn_hidden_dim"]), float(cfg["dropout"])
    net = torch.nn.Sequential(torch.nn.Dropout(drop), torch.nn.Linear(d, h), torch.nn.ReLU(),
                              torch.nn.Dropout(drop), torch.nn.Linear(h, 1))
    lr = cfg["head_lr"]
    opt = torch.optim.Adam(net.parameters(), lr=float(lr["init"]))
    batch, n = int(cfg["batch_size"]), xt.shape[0]
    steps_per_epoch = max((n + batch - 1) // batch, 1)
    max_epochs = int(cfg["max_epochs"])
    total, warm = max_epochs * steps_per_epoch, int(lr["warmup_epochs"]) * steps_per_epoch
    best, best_state, best_epoch, since, step, epochs_run = None, None, 0, 0, 0, 0
    for epoch in range(1, max_epochs + 1):
        net.train()
        order = torch.randperm(n, generator=gen)
        for start in range(0, n, batch):
            idx = order[start:start + batch]
            for group in opt.param_groups:
                group["lr"] = sh.noam_lr(step, total, warm, float(lr["init"]), float(lr["peak"]), float(lr["final"]))
            opt.zero_grad()
            loss = torch.mean((net(xt[idx]).squeeze(1) - yt[idx]) ** 2)
            loss.backward()
            opt.step()
            step += 1
        net.eval()
        with torch.no_grad():
            pred = net(xi).squeeze(1).numpy().astype(np.float64) * y_std + y_mean
        score = -float(np.mean(np.abs(pred - y_in)))      # higher is better; negative inner MAE
        epochs_run = epoch
        if best is None or score > best:
            best, best_epoch, since = score, epoch, 0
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
            raise PpbHeadError(f"Feature shape {f.shape} does not match the head ({d}).")
        if not np.isfinite(f).all():
            raise PpbHeadError("Non-finite features.")
        with torch.no_grad():
            return net(prep(f)).squeeze(1).numpy().astype(np.float64) * y_std + y_mean

    return {"predict": predict, "best_epoch": best_epoch, "epochs_run": epochs_run, "stop_metric": -float(best)}
