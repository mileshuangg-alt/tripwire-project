"""Combine saved per-member panel probabilities into one score per GUI panel drug (shared by herg_panel.py and pgpsub_panel.py).

Itraconazole is the equal-weight mean of its four cis isomers per member, then the mean over the 75 members, exactly as in
pgp_panel_gui.py (D056). Flags at or above the frozen cutoff. Nothing is tuned and no label is read.
"""
from __future__ import annotations

import numpy as np

import tdi_data as td

COLUMNS = ("drug", "n_structures", "p_mean", "p_member_sd", "p_min_member", "p_max_member", "flag", "threshold", "head")


class ComposeStop(RuntimeError):
    """A condition that stops the run."""


def compose(names, probs, saved_means, mapping, threshold: float, head: str) -> list:
    """names: scored row names in saved order; probs: (75, n_rows); saved_means: the scorer's own per-row means (cross-check)."""
    probs = np.asarray(probs, dtype=float)
    if probs.ndim != 2 or probs.shape != (75, len(names)):
        raise ComposeStop(f"member probabilities have shape {probs.shape}, expected (75, {len(names)}).")
    if not np.isfinite(probs).all() or (probs < 0).any() or (probs > 1).any():
        raise ComposeStop("member probabilities are not finite probabilities.")
    if not np.allclose(probs.mean(axis=0), np.asarray(saved_means, dtype=float), atol=2e-8):
        raise ComposeStop("The member probabilities do not reproduce the saved panel means in the saved row order.")
    col = {n: i for i, n in enumerate(names)}
    by_drug = {}
    for m in mapping:
        if m["row_name"] not in col:
            raise ComposeStop(f"{m['row_name']} is missing from the saved panel scores.")
        by_drug.setdefault(m["drug"], []).append((col[m["row_name"]], float(m["weight"])))
    if sum(len(v) for v in by_drug.values()) != len(names):
        raise ComposeStop("The structures map does not cover exactly the scored rows.")
    rows = []
    for drug, items in by_drug.items():
        w = np.array([x[1] for x in items])
        if abs(w.sum() - 1.0) > 1e-9:
            raise ComposeStop(f"{drug}: structure weights do not sum to 1.")
        member = probs[:, [x[0] for x in items]] @ w
        p = float(member.mean())
        rows.append({"drug": drug, "n_structures": len(items), "p_mean": f"{p:.8f}",
                     "p_member_sd": f"{float(member.std(ddof=1)):.8f}", "p_min_member": f"{float(member.min()):.8f}",
                     "p_max_member": f"{float(member.max()):.8f}", "flag": int(p >= threshold),
                     "threshold": f"{threshold:.16g}", "head": head})
    return rows


def write_panel_csv(path, rows) -> str:
    td.write_csv_exclusive(path, COLUMNS, rows)
    return td.sha256_file(path)
