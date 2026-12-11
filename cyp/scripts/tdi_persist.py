"""Refit-and-persist of the frozen TDI heads, and inference with the persisted heads (Tripwire-CYP-013, D038).

One-time authorization: re-run the winning head spec per isoform exactly as tdi_run.py fits it
(same members, same pinned training folds, same frozen-encoder embeddings, same hyperparameters,
same config v3) and change nothing except writing the fitted heads to disk. This script does not
re-implement the fit: it calls tdi_run.process_member unchanged and captures the head objects that
tdi_arms.fit_head builds inside it. It never loads the TDI test file.

  persist   per member: tdi_run.process_member as in `tdi_run.py fit` (reference gate, state hash
            before and after, checkpoint hash), then
              * the member's refit validation probabilities are compared with the recorded sealed
                run (analysis/cyp_013_tdi_test_20261210/tdi_val_predictions.csv, 8-decimal strings);
                any difference above --val-tolerance stops the run (the refit is then not the same
                procedure and nothing further is persisted);
              * the fitted heads are written (logistic: npz of mean/std/w/b; LightGBM: model text);
              * the panel SMILES are embedded with the same frozen encoder (tdi_run.encode) and saved;
              * the heads are reloaded from disk and must reproduce the in-memory panel probabilities.
  predict   loads the persisted heads and saved panel embeddings only (no encoder, no training) and
            writes the 150-member ensemble probability per panel drug and isoform.

Panel drugs with several structures (itraconazole, four cis isomers) are averaged with their
equal mixture weights before the member mean, as the GUI report does for every other output.
Every output goes into a new, empty directory.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import inspect
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO = SCRIPT_DIR.parents[1]
for p in (SCRIPT_DIR, REPO):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_head as th  # noqa: E402
import tdi_run as tr  # noqa: E402

ISOFORMS = td.ISOFORMS
SEALED_VAL = REPO / "analysis/cyp_013_tdi_test_20261210/tdi_val_predictions.csv"


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def panel_structures():
    """Flat CYP SMILES list over the 15 panel drugs, with each drug's slice and mixture weights."""
    from gui_backend import panel as panel_mod

    panel = panel_mod.load_panel()
    smiles, slices, weights = [], {}, {}
    for name, d in panel.items():
        slices[name] = (len(smiles), len(smiles) + len(d["cyp_smiles"]))
        weights[name] = list(d["weights"])
        smiles += d["cyp_smiles"]
    return panel, smiles, slices, weights


# ------------------------------------------------------------------ head capture and persistence
class HeadCapture:
    """Wraps tdi_arms.fit_head: the original function runs untouched; its returned closure is read for the fitted object."""

    def __init__(self):
        self.original = ta.fit_head
        self.captured = []

    def __call__(self, spec, x, y, seed, n_jobs, logistic_defaults):
        result = self.original(spec, x, y, seed, n_jobs, logistic_defaults)
        nonlocals = inspect.getclosurevars(result["predict"]).nonlocals
        key = "head" if spec["kind"] == "logistic" else "model"
        self.captured.append((spec["kind"], nonlocals[key]))
        return result

    def __enter__(self):
        ta.fit_head = self
        return self

    def __exit__(self, *exc):
        ta.fit_head = self.original
        return False


def save_head(kind, obj, path_stem: Path) -> Path:
    if kind == "logistic":
        path = Path(str(path_stem) + ".npz")
        np.savez(path, mean=obj["mean"], std=obj["std"], w=obj["w"], b=np.float64(obj["b"]))
    else:
        path = Path(str(path_stem) + ".txt")
        path.write_text(obj.booster_.model_to_string())
    return path


def load_head(path: Path):
    """Returns predict(features)->probabilities from a persisted head file."""
    path = Path(path)
    if path.suffix == ".npz":
        z = np.load(path)
        head = {"mean": z["mean"], "std": z["std"], "w": z["w"], "b": float(z["b"])}
        return lambda f: th.predict_proba(head, f)
    import lightgbm as lgb

    booster = lgb.Booster(model_str=path.read_text())
    # one thread, as the fit used (n_jobs=1): LightGBM's default OpenMP pool conflicts with torch's on macOS
    return lambda f: booster.predict(np.asarray(f, dtype=np.float64), num_threads=1)


# ------------------------------------------------------------------ sealed-run comparison
def load_sealed_val():
    by_cell = {}
    with open(SEALED_VAL, newline="") as handle:
        for row in csv.DictReader(handle):
            by_cell.setdefault(int(row["cell_index"]), []).append(
                (row["isoform"], row["Molecule_Name"], row["label"], row["purged"], row["p_tdi"]))
    return by_cell


def compare_member(rows, sealed_rows) -> dict:
    mine = [(r["isoform"], r["Molecule_Name"], str(r["label"]), str(r["purged"]), r["p_tdi"]) for r in rows]
    if [m[:4] for m in mine] != [s[:4] for s in sealed_rows]:
        return {"same_rows": False, "max_abs_diff": None, "n": len(mine)}
    diffs = [abs(float(m[4]) - float(s[4])) for m, s in zip(mine, sealed_rows)]
    return {"same_rows": True, "max_abs_diff": max(diffs), "n": len(mine),
            "n_string_mismatch": sum(m[4] != s[4] for m, s in zip(mine, sealed_rows))}


# ------------------------------------------------------------------ persist
def run_persist(args) -> dict:
    if args.authorize_refit_persist is not True:
        raise tr.TdiStop("Refit-and-persist is not authorized (needs --authorize-refit-persist).")
    if args.lgbm_threads != 1:
        raise tr.TdiStop("The sealed run used --lgbm-threads 1; any other value is a different procedure.")
    tp = tr._tp()
    out_dir = tr.new_output_dir(args.out_dir)
    config = tr.load_config(args.config, args.config_sha256)
    require = tr.require_frozen_test_config  # same frozen post-race head_specs check as the sealed run
    require(td.read_json(args.config))
    hashes = {
        "config": args.config_sha256,
        "tdi_train": tr.verify_hash("tdi_train", args.tdi_train, args.tdi_train_sha256),
        "pxr_test": tr.verify_hash("pxr_test", args.pxr_test, args.pxr_test_sha256),
        "dataset": tr.verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": tr.verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    train_rows = td.read_csv_rows(args.tdi_train)
    pxr_smiles = {r["SMILES"] for r in td.read_csv_rows(args.pxr_test)}
    tables = tr.build_tables(train_rows, pxr_smiles, td.inchikey_full)

    cells = tp.expand_member_cells(args.cells)
    members = tp.verify_members(args.run_root, args.trial_index, cells)
    ops = tp.load_ops()
    fp_lookup = None
    assert all(ta.feature_kind(tr.head_spec_for(config, iso)) != "morgan" for iso in ISOFORMS)

    panel, panel_smiles, slices, weights = panel_structures()
    sealed = load_sealed_val()
    holder = {}

    def builder(ops_, member, args_, root):
        built = tp.build_member_model(ops_, member, args_, root)
        holder["model"] = built[0]
        return built

    (out_dir / "heads").mkdir()
    (out_dir / "panel_embeddings").mkdir()
    td.write_json_exclusive(out_dir / "panel_structures.json", {"smiles": panel_smiles, "slices": slices, "weights": weights})
    gate_rows, member_files = [], []
    t_start = time.time()
    for member in members:
        cap = HeadCapture()
        with cap:
            result = tr.process_member(ops, builder, member, args, tables, config, None, fp_lookup=fp_lookup)
        cell = member["cell_index"]
        cmp = compare_member(tr.val_prediction_rows(result), sealed[cell])
        cmp["cell_index"] = cell
        gate_rows.append(cmp)
        if not cmp["same_rows"] or cmp["max_abs_diff"] > args.val_tolerance:
            raise tr.TdiStop(f"Cell {cell}: refit differs from the sealed run ({cmp}); nothing further is persisted.")
        if len(cap.captured) != len(ISOFORMS):
            raise tr.TdiStop(f"Cell {cell}: captured {len(cap.captured)} heads, expected {len(ISOFORMS)}.")
        model = holder["model"]
        before = tr.state_dict_sha256(model)
        emb = tr.encode(model, panel_smiles, args.batch_size)
        if tr.state_dict_sha256(model) != before or before != result["state_sha256"]:
            raise tr.TdiStop(f"Cell {cell}: encoder state changed during panel embedding.")
        emb_path = out_dir / "panel_embeddings" / f"cell_{cell:03d}.npy"
        np.save(emb_path, emb)
        member_files.append(emb_path)
        for iso, (kind, obj) in zip(ISOFORMS, cap.captured):
            path = save_head(kind, obj, out_dir / "heads" / f"cell_{cell:03d}_{iso}")
            member_files.append(path)
            in_memory = (th.predict_proba(obj, emb) if kind == "logistic"
                         else obj.predict_proba(emb)[:, 1])
            reloaded = load_head(path)(emb)
            tol = 1e-12 if kind == "logistic" else 1e-9
            if float(np.max(np.abs(in_memory - reloaded))) > tol:
                raise tr.TdiStop(f"Cell {cell} {iso}: persisted head does not reproduce the in-memory head.")
        print(f"cell {cell:03d} ok  max_val_diff={cmp['max_abs_diff']:.2e}  elapsed={time.time() - t_start:.0f}s", flush=True)

    manifest = {
        "decision": "D038", "mode": "refit_and_persist", "n_members": len(members), "input_sha256": hashes,
        "script_sha256": sha256_file(__file__),
        "tdi_run_sha256": sha256_file(SCRIPT_DIR / "tdi_run.py"),
        "tdi_head_sha256": sha256_file(SCRIPT_DIR / "tdi_head.py"),
        "tdi_data_sha256": sha256_file(SCRIPT_DIR / "tdi_data.py"),
        "tdi_arms_sha256": sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "config_version": config["config_version"], "accelerator": args.accelerator,
        "hostname": socket.gethostname(), "batch_size": args.batch_size, "lgbm_threads": args.lgbm_threads,
        "reference_tolerance": args.reference_tolerance, "val_tolerance": args.val_tolerance,
        "sealed_reference": {"path": str(SEALED_VAL.relative_to(REPO)), "sha256": sha256_file(SEALED_VAL)},
        "refit_vs_sealed_validation": {
            "max_abs_diff_over_members": max(g["max_abs_diff"] for g in gate_rows),
            "n_rows_compared": sum(g["n"] for g in gate_rows),
            "n_string_mismatch": sum(g["n_string_mismatch"] for g in gate_rows),
            "per_member": gate_rows,
        },
        "members": members,
        "files": {str(p.relative_to(out_dir)): sha256_file(p) for p in member_files},
        "training_performed": "TDI heads refit once (authorized); no encoder or inhibition weights trained or changed. The TDI test file was not loaded.",
    }
    td.write_json_exclusive(out_dir / "persist_manifest.json", manifest)
    return manifest


# ------------------------------------------------------------------ predict
def run_predict(args) -> dict:
    heads_dir = Path(args.heads_dir)
    manifest = json.loads((heads_dir / "persist_manifest.json").read_text())
    for rel, expected in manifest["files"].items():
        if sha256_file(heads_dir / rel) != expected:
            raise tr.TdiStop(f"Persisted file changed since it was written: {rel}")
    structures = json.loads((heads_dir / "panel_structures.json").read_text())
    n_members = manifest["n_members"]
    out_dir = tr.new_output_dir(args.out_dir)
    stacks = {iso: [] for iso in ISOFORMS}
    for cell in range(n_members):
        emb = np.load(heads_dir / "panel_embeddings" / f"cell_{cell:03d}.npy")
        for iso in ISOFORMS:
            path = next((heads_dir / "heads").glob(f"cell_{cell:03d}_{iso}.*"))
            stacks[iso].append(load_head(path)(emb))
    rows = []
    per_drug = {}
    for iso in ISOFORMS:
        stack = np.stack(stacks[iso])                      # (members, structures)
        np.save(out_dir / f"panel_member_probs_{iso}.npy", stack)
        for name, (a, b) in structures["slices"].items():
            w = np.asarray(structures["weights"][name], dtype=np.float64)
            per_member = np.average(stack[:, a:b], axis=1, weights=w)       # (members,) after isomer mixture
            per_drug.setdefault(name, {})[iso] = (float(per_member.mean()), float(per_member.std(ddof=1)))
    for name, v in per_drug.items():
        rows.append({"drug": name,
                     "TDI_CYP3A4_prob_mean150": f"{v['CYP3A4'][0]:.8f}", "TDI_CYP3A4_prob_member_sd": f"{v['CYP3A4'][1]:.8f}",
                     "TDI_CYP2D6_prob_mean150": f"{v['CYP2D6'][0]:.8f}", "TDI_CYP2D6_prob_member_sd": f"{v['CYP2D6'][1]:.8f}"})
    td.write_csv_exclusive(out_dir / "panel_tdi_ensemble.csv", list(rows[0]), rows)
    return {"n_drugs": len(rows), "out": str(out_dir)}


# ------------------------------------------------------------------ score arbitrary SMILES with the persisted heads
def run_score(args) -> dict:
    """Embeds a SMILES list with each member's frozen encoder (reference gate and state-hash check as in the fit)
    and saves the embeddings. torch only: LightGBM is never imported here (its OpenMP runtime deadlocks with torch's
    on macOS when loaded in the same process); `apply` then runs the persisted heads in a torch-free process."""
    tp = tr._tp()
    with open(args.smiles_csv, newline="") as handle:
        items = [(r["name"], r["smiles"]) for r in csv.DictReader(handle)]
    smiles = [s for _, s in items]
    out_dir = tr.new_output_dir(args.out_dir)
    members = tp.verify_members(args.run_root, args.trial_index, tp.expand_member_cells(args.cells))
    ops = tp.load_ops()
    t0 = time.time()
    td.write_json_exclusive(out_dir / "items.json", {"items": items})
    for member in members:
        cell = member["cell_index"]
        model, scaler, validation_df = tp.build_member_model(ops, member, args, args.split_manifest_root)
        before = tr.state_dict_sha256(model)
        native = tp.predict_native(model, scaler, validation_df["SMILES"].tolist(), args.batch_size)
        gate = tp.compare_to_reference(validation_df["Molecule_Name"].tolist(), native,
                                       tp.load_reference(args.reference_dir, cell), args.reference_tolerance)
        if not gate["within_tolerance"]:
            raise tr.TdiStop(f"Reference mismatch in cell {cell}: {gate}")
        emb = tr.encode(model, smiles, args.batch_size)
        if tr.state_dict_sha256(model) != before:
            raise tr.TdiStop(f"Cell {cell}: encoder state changed during embedding.")
        np.save(out_dir / f"emb_cell_{cell:03d}.npy", emb)
        if cell % 25 == 0:
            print(f"cell {cell:03d} elapsed={time.time() - t0:.0f}s", flush=True)
    td.write_json_exclusive(out_dir / "embed_manifest.json", {
        "smiles_csv_sha256": sha256_file(args.smiles_csv), "n_members": len(members), "script_sha256": sha256_file(__file__)})
    return {"n": len(items), "out": str(out_dir)}


def run_apply(args) -> dict:
    """Applies the persisted heads to embeddings saved by `score`. No torch, no fitting."""
    heads_dir = Path(args.heads_dir)
    manifest = json.loads((heads_dir / "persist_manifest.json").read_text())
    for rel, expected in manifest["files"].items():
        if sha256_file(heads_dir / rel) != expected:
            raise tr.TdiStop(f"Persisted file changed since it was written: {rel}")
    emb_dir = Path(args.embeddings_dir)
    items = json.loads((emb_dir / "items.json").read_text())["items"]
    stacks = {iso: [] for iso in ISOFORMS}
    for cell in range(manifest["n_members"]):
        emb = np.load(emb_dir / f"emb_cell_{cell:03d}.npy")
        for iso in ISOFORMS:
            stacks[iso].append(load_head(next((heads_dir / "heads").glob(f"cell_{cell:03d}_{iso}.*")))(emb))
    rows = []
    for k, (name, smi) in enumerate(items):
        row = {"name": name, "smiles": smi}
        for iso in ISOFORMS:
            col = np.stack(stacks[iso])[:, k]
            row[f"p_tdi_{iso}_mean150"] = f"{col.mean():.8f}"
            row[f"p_tdi_{iso}_member_sd"] = f"{col.std(ddof=1):.8f}"
        rows.append(row)
    out_dir = tr.new_output_dir(args.out_dir)
    td.write_csv_exclusive(out_dir / "scored.csv", list(rows[0]), rows)
    return {"n": len(rows), "out": str(out_dir)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("persist")
    for name in ("config", "config-sha256", "tdi-train", "tdi-train-sha256", "pxr-test", "pxr-test-sha256",
                 "split-manifest-root", "out-dir", "run-root", "dataset", "dataset-sha256", "original-split",
                 "original-split-sha256", "reference-dir", "executor-source-dir", "executor-source-sha256", "cells"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--trial-index", required=True, type=int)
    p.add_argument("--reference-tolerance", required=True, type=float)
    p.add_argument("--val-tolerance", required=True, type=float)
    p.add_argument("--batch-size", required=True, type=int)
    p.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    p.add_argument("--lgbm-threads", required=True, type=int)
    p.add_argument("--authorize-inference", action="store_true")
    p.add_argument("--authorize-refit-persist", action="store_true")
    sc = sub.add_parser("score")
    for name in ("smiles-csv", "out-dir", "split-manifest-root", "run-root", "dataset", "dataset-sha256",
                 "original-split", "original-split-sha256", "reference-dir", "executor-source-dir",
                 "executor-source-sha256", "cells"):
        sc.add_argument(f"--{name}", required=True)
    sc.add_argument("--trial-index", required=True, type=int)
    sc.add_argument("--reference-tolerance", required=True, type=float)
    sc.add_argument("--batch-size", required=True, type=int)
    sc.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    ap_ = sub.add_parser("apply")
    ap_.add_argument("--heads-dir", required=True)
    ap_.add_argument("--embeddings-dir", required=True)
    ap_.add_argument("--out-dir", required=True)
    q = sub.add_parser("predict")
    q.add_argument("--heads-dir", required=True)
    q.add_argument("--out-dir", required=True)
    args = parser.parse_args(argv)
    if args.mode == "persist":
        if not args.authorize_inference:
            raise tr.TdiStop("--authorize-inference is required.")
        args.timing_only_cell = None
        tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
        result = run_persist(args)
        print(json.dumps(result["refit_vs_sealed_validation"]["max_abs_diff_over_members"]))
    elif args.mode == "apply":
        print(json.dumps(run_apply(args)))
    elif args.mode == "score":
        tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
        result = run_score(args)
        print(json.dumps(result))
    else:
        result = run_predict(args)
        print(json.dumps(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
