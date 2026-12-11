"""Head specifications for the D038 three-arm head race (Tripwire-CYP-013).

A head spec is one of
  {"kind": "logistic", "l2": float, "class_weight": null | "balanced"}      on frozen embeddings
  {"kind": "lgbm_embedding", "params": {...frozen LightGBM params...}}      on frozen embeddings
  {"kind": "lgbm_morgan",    "params": {...frozen LightGBM params...}}      on ECFP4 (r=2, 2048)

LightGBM runs with no early stopping and no validation data: the number of trees is fixed by the
frozen params, so nothing about a validation fold can influence a fit. random_state is the
member's training seed. The thread count is not a scientific constant; it is passed in and
recorded by the caller. lightgbm and rdkit are imported lazily.
"""
from __future__ import annotations

import numpy as np

import tdi_head as th

KINDS = ("logistic", "lgbm_embedding", "lgbm_morgan")
LGBM_PARAMS = frozenset({
    "objective", "n_estimators", "learning_rate", "num_leaves", "max_depth", "min_child_samples",
    "subsample", "subsample_freq", "colsample_bytree", "reg_lambda", "deterministic", "force_row_wise",
})


class ArmError(RuntimeError):
    """A condition that stops the run."""


def validate_spec(spec: dict) -> dict:
    kind = spec.get("kind")
    if kind not in KINDS:
        raise ArmError(f"Unknown head kind {kind!r}.")
    if kind == "logistic":
        if float(spec.get("l2", 0)) <= 0:
            raise ArmError("Logistic spec needs a positive l2.")
        if spec.get("class_weight") not in (None, "balanced"):
            raise ArmError("class_weight must be null or 'balanced'.")
    else:
        params = spec.get("params")
        if not isinstance(params, dict) or not params:
            raise ArmError("LightGBM spec needs params.")
        unknown = set(params) - LGBM_PARAMS
        if unknown:
            raise ArmError(f"Unexpected LightGBM params: {sorted(unknown)}")
        for banned in ("early_stopping_round", "early_stopping_rounds", "random_state", "seed"):
            if banned in params:
                raise ArmError(f"LightGBM param {banned} is not allowed (no early stopping; seed is the member's).")
    return spec


def feature_kind(spec: dict) -> str:
    return "morgan" if spec["kind"] == "lgbm_morgan" else "embedding"


def fit_head(spec: dict, x, y, seed: int, n_jobs, logistic_defaults: dict) -> dict:
    """Fit one head. Returns {"predict": callable, "converged": bool|None, "iterations": int}."""
    validate_spec(spec)
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=int)
    if spec["kind"] == "logistic":
        weights = th.balanced_weights(y) if spec.get("class_weight") == "balanced" else None
        head = th.fit_logistic(
            x, y, l2=float(spec["l2"]), max_iter=logistic_defaults["max_iter"],
            tol=logistic_defaults["tol"], sample_weight=weights,
        )
        return {"predict": lambda f: th.predict_proba(head, f), "converged": head["converged"],
                "iterations": head["n_iter"]}
    if n_jobs is None or int(n_jobs) < 1:
        raise ArmError("LightGBM heads need an explicit positive thread count.")
    if len(np.unique(y)) < 2:
        raise ArmError("Training labels must contain both classes.")
    if not np.isfinite(x).all():
        raise ArmError("Non-finite features.")
    import lightgbm as lgb

    model = lgb.LGBMClassifier(**spec["params"], random_state=int(seed), n_jobs=int(n_jobs), verbose=-1)
    model.fit(x, y)

    def predict(f):
        f = np.asarray(f, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != x.shape[1]:
            raise ArmError(f"Feature shape {f.shape} does not match the fitted head ({x.shape[1]}).")
        return model.predict_proba(f)[:, 1].astype(np.float64)

    return {"predict": predict, "converged": None, "iterations": int(spec["params"]["n_estimators"])}


def make_fingerprint_lookup():
    """Callable smiles_list -> (n, 2048) float64 ECFP4 matrix, caching per SMILES across members."""
    import ecfp4

    cache = {}

    def lookup(smiles_list):
        missing = [s for s in dict.fromkeys(smiles_list) if s not in cache]
        for s in missing:
            cache[s] = ecfp4.smiles_to_ecfp4(s).astype(np.float64)
        if not smiles_list:
            return np.empty((0, ecfp4.N_BITS))
        return np.stack([cache[s] for s in smiles_list], axis=0)

    return lookup
