"""TDI head on the frozen updated-T121 encoders: preparation, timing and fit (Tripwire-CYP-013, D038).

Three subcommands (prep, fit, and tune, the L2 tuning of the D038 amendment: development matrix
only, never loads the test file, frozen grid and AUPRC selection rule in the tuning config).

  prep   No model, no GPU. Builds the paired TDI label tables from the preserved train TDI file,
         applies the PXR purge flags, routes the labels through the pinned D007 fold manifests and
         writes the split-size / positive-count / dropped-row report. Reads only.

  fit    Loads the 150 updated-T121 member checkpoints exactly as t121_potency_predict does
         (strict load, eval mode, reference-prediction gate), takes each member's frozen encoder
         embedding (Chemprop MPNN.fingerprint), fits one logistic TDI head per isoform on that
         member's pinned training fold (PXR-purged rows removed from training only) and scores the
         member's pinned validation fold. The encoder is never modified: a SHA-256 of the full
         model state is taken before and after, the saved reference predictions must reproduce
         within tolerance, and the checkpoint hash must match result.json. Any failure stops the
         run. Scoring on the released TDI test file is a separate, explicitly authorized switch.

Nothing has a default path, tolerance or accelerator. Every output goes into a new, empty
directory. The only scientific constants live in the frozen config JSON, whose SHA-256 is
required on the command line and recorded in every manifest.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_head as th  # noqa: E402

N_MEMBERS = 150
ISOFORMS = td.ISOFORMS

METRIC_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "isoform",
    "n_train", "n_train_pos", "n_train_purged_removed", "n_val", "n_val_pos",
    "auprc", "auroc", "head_converged", "head_iterations",
)
VAL_COLUMNS = ("cell_index", "isoform", "Molecule_Name", "label", "purged", "p_tdi")
TEST_COLUMNS = ("isoform", "Molecule_Name", "label", "p_tdi_mean150")

TEST_NOTE = (
    "The released CYP2D6 TDI test file has only 44 positive compounds, so CYP2D6 test metrics are "
    "noisy. CYP2D6 positive prevalence differs between train (21.7%) and test (5.9%)."
)
PURGE_NOTE = (
    "The PXR purge was applied to TDI head training rows only. Validation and test rows are not "
    "purged; each validation prediction row carries a purged flag so metrics can be recomputed "
    "without PXR-matched compounds."
)


TUNE_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "isoform", "l2",
    "n_train", "n_val", "n_val_pos", "auprc", "auroc", "head_converged", "head_iterations",
)
SELECTION_BIAS_NOTE = (
    "The selected l2's development-matrix AUPRC is the best of the grid and is selection-biased. "
    "The released-test-file score is the unbiased figure."
)


class TdiStop(RuntimeError):
    """A condition that stops the run; nothing is aggregated or substituted."""


def resolve_l2(head_cfg: dict, isoform: str) -> float:
    """l2 for one isoform: a single number applies to both, or a per-isoform mapping."""
    if "l2" not in head_cfg:
        raise TdiStop("Head config has no 'l2'.")
    value = head_cfg["l2"]
    if isinstance(value, dict):
        if set(value) != set(ISOFORMS):
            raise TdiStop(f"Per-isoform l2 must name exactly {ISOFORMS}; got {sorted(value)}.")
        value = value[isoform]
    value = float(value)
    if value <= 0:
        raise TdiStop(f"l2 must be positive; got {value}.")
    return value


# ------------------------------------------------------------------------ shared inputs
def verify_hash(role: str, path, expected: str) -> str:
    actual = td.sha256_file(path)
    if actual != expected:
        raise TdiStop(f"{role} hash mismatch: {actual} != {expected}")
    return actual


def load_config(path, expected_sha256: str) -> dict:
    verify_hash("config", path, expected_sha256)
    config = td.read_json(path)
    for key in ("head", "isoforms", "purge", "metrics"):
        if key not in config:
            raise TdiStop(f"Config is missing '{key}'.")
    if tuple(config["isoforms"]) != ISOFORMS:
        raise TdiStop(f"Config isoforms {config['isoforms']} differ from {ISOFORMS}.")
    for isoform in ISOFORMS:
        resolve_l2(config["head"], isoform)
    return config


def new_output_dir(path) -> Path:
    out = Path(path)
    out.mkdir(parents=True, exist_ok=False)
    return out


def build_tables(train_rows, pxr_smiles, key_fn=None) -> dict:
    """Per isoform: flagged paired records, drop summary and purge summary.

    key_fn (e.g. td.inchikey_full) adds the full-InChIKey match as an additional, separately
    reported purge criterion; None means exact SMILES only.
    """
    purge_keys, key_failures = set(), 0
    if key_fn is not None:
        purge_keys, key_failures = td.purge_key_set(sorted(pxr_smiles), key_fn)
    tables = {}
    for isoform in ISOFORMS:
        kept, drops = td.build_paired_table(train_rows, isoform)
        flagged = td.flag_purge(kept, pxr_smiles, purge_keys, key_fn)
        tables[isoform] = {
            "records": flagged,
            "drops": td.summarize_drops(drops),
            "n_input_rows": len(train_rows),
            "purge": td.purge_summary(flagged),
            "pxr_structures_without_key": key_failures,
        }
    return tables


def fold_identities():
    return [(rep, fold) for rep in td.REPETITIONS for fold in td.FOLDS]


def fold_size_rows(tables, manifest_root) -> tuple:
    """(rows, union_of_pinned_names). One row per (repetition, fold, isoform)."""
    rows, pinned = [], set()
    for rep, fold in fold_identities():
        manifest = td.read_json(td.manifest_path(manifest_root, rep, fold))
        pinned |= set(manifest["training_names"]) | set(manifest["validation_names"])
        for isoform in ISOFORMS:
            routed = td.route_records(tables[isoform]["records"], manifest)
            eligible = td.training_eligible(routed["train"])
            train_c, elig_c = td.count_labels(routed["train"]), td.count_labels(eligible)
            val_c = td.count_labels(routed["validation"])
            rows.append({
                "repetition": rep, "fold": fold, "isoform": isoform,
                "train_paired": train_c["n"], "train_paired_pos": train_c["positives"],
                "train_after_purge": elig_c["n"], "train_after_purge_pos": elig_c["positives"],
                "validation": val_c["n"], "validation_pos": val_c["positives"],
                "unrouted_paired": routed["unrouted"],
            })
    return rows, pinned


FOLD_COLUMNS = (
    "repetition", "fold", "isoform", "train_paired", "train_paired_pos", "train_after_purge",
    "train_after_purge_pos", "validation", "validation_pos", "unrouted_paired",
)


def summarize_fold_rows(rows) -> dict:
    out = {}
    for isoform in ISOFORMS:
        sel = [r for r in rows if r["isoform"] == isoform]
        entry = {}
        for column in FOLD_COLUMNS[3:]:
            values = [r[column] for r in sel]
            entry[column] = {"min": min(values), "max": max(values), "mean": float(np.mean(values))}
        out[isoform] = entry
    return out


# --------------------------------------------------------------------------- prep mode
def render_prep_markdown(report: dict) -> str:
    lines = [
        "# TDI head preparation report (D038, Tripwire-CYP-013)", "",
        f"Train TDI file rows: {report['train_tdi_rows']}. Held-out PXR structures: "
        f"{report['pxr_structures']} (full-InChIKey failures: {report['pxr_structures_without_key']}).", "",
        "Labels are single 30-minute preincubation endpoints, paired compounds only.", "",
    ]
    for isoform in ISOFORMS:
        t = report["isoforms"][isoform]
        lines += [
            f"## {isoform}", "",
            f"- paired labels: {t['purge']['before']['n']} ({t['purge']['before']['positives']} positive)",
            f"- PXR purge (training only): exact SMILES {t['purge']['purged_exact']['n']} "
            f"({t['purge']['purged_exact']['positives']} positive); additional by InChIKey "
            f"{t['purge']['purged_inchikey_additional']['n']} "
            f"({t['purge']['purged_inchikey_additional']['positives']} positive); "
            f"remaining {t['purge']['after']['n']} ({t['purge']['after']['positives']} positive)",
            "- rows dropped (never labels):",
        ]
        for reason, c in sorted(t["drops"].items()):
            lines.append(f"  - {reason}: {c['n']} rows ({c['positives']} labelled positive)")
        fs = report["fold_size_summary"][isoform]
        lines += [
            f"- pinned folds (50): training after purge {fs['train_after_purge']['min']} to "
            f"{fs['train_after_purge']['max']} (positives {fs['train_after_purge_pos']['min']} to "
            f"{fs['train_after_purge_pos']['max']}); validation {fs['validation']['min']} to "
            f"{fs['validation']['max']} (positives {fs['validation_pos']['min']} to "
            f"{fs['validation_pos']['max']})",
            f"- paired labels in no pinned fold (never used): "
            f"{report['paired_outside_pinned_pool'][isoform]}", "",
        ]
    lines += [PURGE_NOTE, "", TEST_NOTE, ""]
    return "\n".join(lines)


def run_prep(args, key_fn=td.inchikey_full) -> dict:
    out_dir = new_output_dir(args.out_dir)
    config = load_config(args.config, args.config_sha256)
    hashes = {
        "config": args.config_sha256,
        "tdi_train": verify_hash("tdi_train", args.tdi_train, args.tdi_train_sha256),
        "pxr_test": verify_hash("pxr_test", args.pxr_test, args.pxr_test_sha256),
    }
    train_rows = td.read_csv_rows(args.tdi_train)
    pxr_smiles = {r["SMILES"] for r in td.read_csv_rows(args.pxr_test)}
    tables = build_tables(train_rows, pxr_smiles, key_fn)
    fold_rows, pinned = fold_size_rows(tables, args.split_manifest_root)
    outside = {
        iso: sum(1 for r in tables[iso]["records"] if r["Molecule_Name"] not in pinned)
        for iso in ISOFORMS
    }
    report = {
        "decision": "D038", "mode": "prep", "config_version": config["config_version"],
        "input_sha256": hashes, "train_tdi_rows": len(train_rows),
        "pxr_structures": len(pxr_smiles),
        "pxr_structures_without_key": tables[ISOFORMS[0]]["pxr_structures_without_key"],
        "isoforms": {
            iso: {"drops": tables[iso]["drops"], "purge": tables[iso]["purge"],
                  "n_input_rows": tables[iso]["n_input_rows"]}
            for iso in ISOFORMS
        },
        "fold_size_summary": summarize_fold_rows(fold_rows),
        "paired_outside_pinned_pool": outside,
        "purge_note": PURGE_NOTE, "test_note": TEST_NOTE,
        "script_sha256": td.sha256_file(__file__), "hostname": socket.gethostname(),
    }
    for iso in ISOFORMS:
        td.write_csv_exclusive(out_dir / f"tdi_labels_{iso}.csv", td.TABLE_COLUMNS, tables[iso]["records"])
    td.write_csv_exclusive(out_dir / "tdi_fold_sizes.csv", FOLD_COLUMNS, fold_rows)
    td.write_json_exclusive(out_dir / "tdi_prep_report.json", report)
    with open(out_dir / "tdi_prep_report.md", "x") as handle:
        handle.write(render_prep_markdown(report))
    return report


# ---------------------------------------------------------- model-dependent helpers (fit)
def _tp():
    import t121_potency_predict as tp

    return tp


def _vi():
    import t121_validation_inference as vi

    return vi


def state_dict_sha256(model) -> str:
    """SHA-256 over every tensor of the model state, in sorted-key order."""
    digest = hashlib.sha256()
    state = model.state_dict()
    for key in sorted(state):
        tensor = state[key].detach().cpu().contiguous()
        digest.update(key.encode())
        digest.update(str(tuple(tensor.shape)).encode())
        digest.update(str(tensor.dtype).encode())
        digest.update(tensor.numpy().tobytes())
    return digest.hexdigest()


def encode(model, smiles_list, batch_size: int):
    """Frozen-encoder embeddings (MPNN.fingerprint), in order. Eval mode and inference_mode only."""
    import torch
    from chemprop import data

    if model.training:
        raise TdiStop("Model must be in eval mode before embedding.")
    points = [data.MoleculeDatapoint.from_smi(s) for s in smiles_list]
    loader = data.build_dataloader(
        data.MoleculeDataset(points), batch_size=batch_size, num_workers=0,
        shuffle=False, drop_last=False,
    )
    chunks = []
    with torch.inference_mode():
        for batch in loader:
            chunks.append(model.fingerprint(batch[0], batch[1], batch[2]).detach().cpu().numpy())
    result = np.concatenate(chunks, axis=0).astype(np.float64)
    if result.ndim != 2 or result.shape[0] != len(smiles_list) or not np.isfinite(result).all():
        raise TdiStop(f"Embedding has the wrong shape or is non-finite: {result.shape}.")
    if model.training:
        raise TdiStop("Model left eval mode during embedding.")
    return result


def require_frozen_test_config(raw: dict) -> None:
    """Test scoring needs the frozen post-race head config: per-isoform head specs and a 'race'
    provenance block. The untuned v1 and the pre-race v2 configs cannot score the test file."""
    if "race" not in raw or not isinstance(raw.get("head_specs"), dict):
        raise TdiStop(
            "Test scoring needs the frozen post-race head config (per-isoform head_specs and a "
            "'race' provenance block); the v1 and v2 head configs cannot score the test file."
        )
    for isoform in ISOFORMS:
        if isoform not in raw["head_specs"]:
            raise TdiStop(f"Post-race config has no head spec for {isoform}.")
        ta.validate_spec(raw["head_specs"][isoform])


def head_spec_for(config, isoform: str) -> dict:
    """The head spec for one isoform: config["head_specs"][isoform] if present (post-race config),
    otherwise the logistic head of config["head"] (v1 / v2 behaviour, unchanged)."""
    specs = config.get("head_specs")
    if specs is not None:
        if set(specs) != set(ISOFORMS):
            raise TdiStop(f"head_specs must name exactly {ISOFORMS}; got {sorted(specs)}.")
        return ta.validate_spec(specs[isoform])
    return {"kind": "logistic", "l2": resolve_l2(config["head"], isoform), "class_weight": None}


def fit_member_heads(config, routed_by_iso, embed_lookup, test_records_by_iso=None,
                     fp_lookup=None, seed=None, n_jobs=None) -> dict:
    """Fit one head per isoform for one member. Pure given the feature lookups.

    routed_by_iso: iso -> {"train": [...], "validation": [...]} (train rows still carry purged flags)
    embed_lookup:  callable(list_of_smiles) -> (n, d) frozen-encoder embeddings
    fp_lookup:     callable(list_of_smiles) -> (n, 2048) ECFP4 (only for lgbm_morgan heads)
    Returns per-isoform metrics, validation probabilities and (optionally) test probabilities.
    """
    head_cfg = config["head"]
    out = {}
    for isoform in ISOFORMS:
        spec = head_spec_for(config, isoform)
        if ta.feature_kind(spec) == "morgan":
            if fp_lookup is None:
                raise TdiStop("A Morgan-fingerprint head needs a fingerprint lookup.")
            lookup = fp_lookup
        else:
            lookup = embed_lookup
        train_all = routed_by_iso[isoform]["train"]
        train = td.training_eligible(train_all)
        val = routed_by_iso[isoform]["validation"]
        head = ta.fit_head(
            spec, lookup([r["SMILES"] for r in train]), [r["label"] for r in train],
            seed=seed, n_jobs=n_jobs, logistic_defaults=head_cfg,
        )
        p_val = head["predict"](lookup([r["SMILES"] for r in val])) if val else np.empty(0)
        metrics = td.binary_metrics([r["label"] for r in val], p_val)
        entry = {
            "n_train": len(train), "n_train_pos": sum(r["label"] for r in train),
            "n_train_purged_removed": len(train_all) - len(train),
            "n_val": metrics["n"], "n_val_pos": metrics["n_pos"],
            "auprc": metrics["auprc"], "auroc": metrics["auroc"],
            "head_converged": head["converged"], "head_iterations": head["iterations"],
            "val_records": val, "p_val": p_val,
        }
        if test_records_by_iso is not None:
            test = test_records_by_iso[isoform]
            entry["p_test"] = head["predict"](lookup([r["SMILES"] for r in test]))
        out[isoform] = entry
    return out


def process_member(ops, builder, member, args, tables, config, test_tables=None, l2_grid=None,
                   race_arms=None, fp_lookup=None) -> dict:
    """One member end to end. With l2_grid (tune mode) every l2 is fitted on the same embeddings;
    with race_arms (race mode, arm name -> head spec) every arm is fitted on the same member
    features. Tune and race modes never take a test table."""
    if (l2_grid is not None or race_arms is not None) and test_tables is not None:
        raise TdiStop("Tuning and the head race never load the test file.")
    if l2_grid is not None and race_arms is not None:
        raise TdiStop("Tune and race modes are separate.")
    n_jobs = getattr(args, "lgbm_threads", None)
    tp = _tp()
    cell_index = member["cell_index"]
    timing = {}
    t0 = time.time()
    model, scaler, validation_df = builder(ops, member, args, args.split_manifest_root)
    timing["build_seconds"] = time.time() - t0
    state_before = state_dict_sha256(model)

    t1 = time.time()
    names = validation_df["Molecule_Name"].tolist()
    native = tp.predict_native(model, scaler, validation_df["SMILES"].tolist(), args.batch_size)
    gate = tp.compare_to_reference(
        names, native, tp.load_reference(args.reference_dir, cell_index), args.reference_tolerance,
    )
    gate["cell_index"] = cell_index
    timing["gate_seconds"] = time.time() - t1
    if not gate["within_tolerance"]:
        raise TdiStop(f"Reference mismatch in cell {cell_index}: {gate}")

    manifest_path = td.manifest_path(args.split_manifest_root, member["repetition"], member["fold"])
    if td.sha256_file(manifest_path) != member["split_manifest_sha256"]:
        raise TdiStop(f"Cell {cell_index}: split manifest hash mismatch.")
    manifest = td.read_json(manifest_path)
    routed = {iso: td.route_records(tables[iso]["records"], manifest) for iso in ISOFORMS}
    test_records = (
        {iso: test_tables[iso]["records"] for iso in ISOFORMS} if test_tables is not None else None
    )

    needed = set()
    for iso in ISOFORMS:
        needed |= {r["SMILES"] for r in routed[iso]["train"]}
        needed |= {r["SMILES"] for r in routed[iso]["validation"]}
        if test_records is not None:
            needed |= {r["SMILES"] for r in test_records[iso]}
    ordered = sorted(needed)
    t2 = time.time()
    matrix = encode(model, ordered, args.batch_size)
    timing["embed_seconds"] = time.time() - t2
    index = {s: i for i, s in enumerate(ordered)}

    def lookup(smiles_list):
        return matrix[[index[s] for s in smiles_list]] if smiles_list else np.empty((0, matrix.shape[1]))

    t3 = time.time()
    fitted, fitted_grid, fitted_race = None, None, None
    if race_arms is not None:
        fitted_race = {
            arm: fit_member_heads(
                {**config, "head_specs": {iso: spec for iso in ISOFORMS}}, routed, lookup, None,
                fp_lookup, member["seed"], n_jobs,
            )
            for arm, spec in race_arms.items()
        }
    elif l2_grid is None:
        fitted = fit_member_heads(config, routed, lookup, test_records, fp_lookup, member["seed"], n_jobs)
    else:
        fitted_grid = {
            l2: fit_member_heads({**config, "head": {**config["head"], "l2": l2}}, routed, lookup, None)
            for l2 in l2_grid
        }
    timing["head_seconds"] = time.time() - t3

    state_after = state_dict_sha256(model)
    if state_after != state_before:
        raise TdiStop(f"Cell {cell_index}: model state changed during TDI processing.")
    if tp.vi.sha256_file(Path(args.run_root) / "trials" / f"trial_{args.trial_index:03d}"
                         / "cells" / f"cell_{cell_index:03d}" / "fit" / "best.ckpt") != member["checkpoint_sha256"]:
        raise TdiStop(f"Cell {cell_index}: checkpoint hash changed.")
    timing["member_seconds"] = time.time() - t0
    return {
        "member": member, "gate": gate, "fitted": fitted, "fitted_grid": fitted_grid,
        "fitted_race": fitted_race, "timing": timing,
        "state_sha256": state_before, "embedding_dim": int(matrix.shape[1]),
        "n_embedded": len(ordered),
    }


# ------------------------------------------------------------------ aggregation (pure)
def member_metric_rows(result) -> list:
    member = result["member"]
    rows = []
    for isoform in ISOFORMS:
        f = result["fitted"][isoform]
        rows.append({
            "cell_index": member["cell_index"], "repetition": member["repetition"],
            "fold": member["fold"], "seed": member["seed"], "isoform": isoform,
            **{k: f[k] for k in METRIC_COLUMNS[5:]},
        })
    return rows


def val_prediction_rows(result) -> list:
    rows = []
    for isoform in ISOFORMS:
        f = result["fitted"][isoform]
        for record, p in zip(f["val_records"], f["p_val"]):
            rows.append({
                "cell_index": result["member"]["cell_index"], "isoform": isoform,
                "Molecule_Name": record["Molecule_Name"], "label": record["label"],
                "purged": record["purged"], "p_tdi": f"{p:.8f}",
            })
    return rows


def dev_summary(metric_rows) -> dict:
    out = {}
    for isoform in ISOFORMS:
        sel = [r for r in metric_rows if r["isoform"] == isoform]
        out[isoform] = {
            "n_members": len(sel),
            "auprc": td.mean_sd([r["auprc"] for r in sel]),
            "auroc": td.mean_sd([r["auroc"] for r in sel]),
            "members_not_converged": sum(1 for r in sel if not r["head_converged"]),
        }
    return out


def test_ensemble(results, test_tables) -> dict:
    """Equal-weight mean probability over all members; metrics per isoform on paired test rows."""
    if len(results) != N_MEMBERS:
        raise TdiStop(f"Test scoring needs all {N_MEMBERS} members; got {len(results)}.")
    out = {}
    for isoform in ISOFORMS:
        records = test_tables[isoform]["records"]
        stack = np.stack([r["fitted"][isoform]["p_test"] for r in results], axis=0)
        if stack.shape != (N_MEMBERS, len(records)):
            raise TdiStop(f"Test probability stack {stack.shape} does not match {len(records)} rows.")
        mean_p = stack.mean(axis=0)
        labels = [r["label"] for r in records]
        member_metrics = [td.binary_metrics(labels, stack[i]) for i in range(N_MEMBERS)]
        out[isoform] = {
            "records": records, "mean_p": mean_p, "stack": stack,
            "ensemble_metrics": td.binary_metrics(labels, mean_p),
            "member_auprc": td.mean_sd([m["auprc"] for m in member_metrics]),
            "member_auroc": td.mean_sd([m["auroc"] for m in member_metrics]),
        }
    return out


def timing_record(member_result, requested_wall_seconds, score_test: bool) -> dict:
    seconds = member_result["timing"]["member_seconds"]
    total = seconds * N_MEMBERS
    record = {
        "mode": "timing_only", "cell_index": member_result["member"]["cell_index"],
        "score_test": score_test, "timing": member_result["timing"],
        "per_member_seconds": seconds, "n_members": N_MEMBERS,
        "extrapolated_total_seconds": total,
        "extrapolation_rule": "per-member seconds times 150; a straight multiple, not a guarantee",
        "requested_wall_seconds": requested_wall_seconds,
        "gate": member_result["gate"], "state_sha256": member_result["state_sha256"],
        "embedding_dim": member_result["embedding_dim"], "n_embedded": member_result["n_embedded"],
    }
    if requested_wall_seconds is not None:
        record["extrapolated_fraction_of_requested_wall"] = total / requested_wall_seconds
        record["fits_requested_wall"] = bool(total < requested_wall_seconds)
    return record


# ------------------------------------------------------------------------------ fit mode
def prepare_executor_import(executor_dir, expected_sha256: str) -> None:
    source = Path(executor_dir) / "cyp007_cell_fit.py"
    verify_hash("executor_source", source, expected_sha256)
    for directory in (str(executor_dir), str(SCRIPT_DIR)):
        if directory not in sys.path:
            sys.path.insert(0, directory)


def run_fit(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise TdiStop("TDI head fitting on the frozen encoders is not authorized.")
    if args.score_test and args.authorize_test_scoring is not True:
        raise TdiStop("Scoring on the released TDI test file needs --authorize-test-scoring.")
    if args.score_test and not (args.tdi_test and args.tdi_test_sha256):
        raise TdiStop("--score-test needs --tdi-test and --tdi-test-sha256.")
    if args.score_test:
        require_frozen_test_config(td.read_json(args.config))
    tp = _tp()
    vi = tp.vi
    builder = tp.build_member_model if builder is None else builder
    out_dir = new_output_dir(args.out_dir)
    config = load_config(args.config, args.config_sha256)
    hashes = {
        "config": args.config_sha256,
        "tdi_train": verify_hash("tdi_train", args.tdi_train, args.tdi_train_sha256),
        "pxr_test": verify_hash("pxr_test", args.pxr_test, args.pxr_test_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    train_rows = td.read_csv_rows(args.tdi_train)
    pxr_smiles = {r["SMILES"] for r in td.read_csv_rows(args.pxr_test)}
    tables = build_tables(train_rows, pxr_smiles, td.inchikey_full)
    test_tables = None
    if args.score_test:
        hashes["tdi_test"] = verify_hash("tdi_test", args.tdi_test, args.tdi_test_sha256)
        test_tables = build_tables(td.read_csv_rows(args.tdi_test), pxr_smiles, td.inchikey_full)

    cells = tp.expand_member_cells(args.cells)
    timing_cell = args.timing_only_cell
    if timing_cell is not None:
        if timing_cell not in cells:
            raise TdiStop(f"--timing-only-cell {timing_cell} is not among --cells.")
        members = [tp.verify_cell(args.run_root, args.trial_index, timing_cell)]
    else:
        members = tp.verify_members(args.run_root, args.trial_index, cells)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup() if any(
        ta.feature_kind(head_spec_for(config, iso)) == "morgan" for iso in ISOFORMS
    ) else None

    if timing_cell is not None:
        started = time.time()
        result = process_member(ops, builder, members[0], args, tables, config, test_tables,
                                fp_lookup=fp_lookup)
        record = timing_record(result, args.requested_wall_seconds, bool(args.score_test))
        record.update({
            "accelerator": args.accelerator, "hostname": socket.gethostname(),
            "batch_size": args.batch_size, "total_seconds_including_setup": time.time() - started,
            "input_sha256": hashes,
        })
        td.write_json_exclusive(out_dir / f"tdi_timing_cell_{timing_cell:03d}.json", record)
        return record

    results = []
    for member in members:
        results.append(process_member(ops, builder, member, args, tables, config, test_tables,
                                      fp_lookup=fp_lookup))
    metric_rows = [row for r in results for row in member_metric_rows(r)]
    td.write_csv_exclusive(out_dir / "tdi_member_metrics.csv", METRIC_COLUMNS, metric_rows)
    td.write_csv_exclusive(
        out_dir / "tdi_val_predictions.csv", VAL_COLUMNS,
        [row for r in results for row in val_prediction_rows(r)],
    )
    summary = {"dev_matrix": dev_summary(metric_rows)}
    outputs = ["tdi_member_metrics.csv", "tdi_val_predictions.csv"]
    if test_tables is not None:
        ensemble = test_ensemble(results, test_tables)
        rows = []
        for isoform in ISOFORMS:
            for record, p in zip(ensemble[isoform]["records"], ensemble[isoform]["mean_p"]):
                rows.append({"isoform": isoform, "Molecule_Name": record["Molecule_Name"],
                             "label": record["label"], "p_tdi_mean150": f"{p:.8f}"})
            with open(out_dir / f"tdi_test_member_probs_{isoform}.npy", "xb") as handle:
                np.save(handle, ensemble[isoform]["stack"])
        td.write_csv_exclusive(out_dir / "tdi_test_ensemble.csv", TEST_COLUMNS, rows)
        outputs += ["tdi_test_ensemble.csv"] + [f"tdi_test_member_probs_{i}.npy" for i in ISOFORMS]
        summary["test"] = {
            iso: {
                "ensemble": ensemble[iso]["ensemble_metrics"],
                "member_auprc": ensemble[iso]["member_auprc"],
                "member_auroc": ensemble[iso]["member_auroc"],
                "n_dropped_input_rows": test_tables[iso]["drops"],
            }
            for iso in ISOFORMS
        }
        summary["test_note"] = TEST_NOTE
    manifest = {
        "decision": "D038", "mode": "fit", "n_members": len(results),
        "input_sha256": hashes, "script_sha256": td.sha256_file(__file__),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_head.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_data.py"),
        "config_version": config["config_version"],
        "accelerator": args.accelerator, "hostname": socket.gethostname(),
        "batch_size": args.batch_size, "reference_tolerance": args.reference_tolerance,
        "members": [
            {**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
             "seconds": r["timing"]["member_seconds"]} for r in results
        ],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "inhibition_output_untouched": True,
        "tables": {iso: {"drops": tables[iso]["drops"], "purge": tables[iso]["purge"]} for iso in ISOFORMS},
        "purge_note": PURGE_NOTE, "summary": summary, "outputs": outputs,
        "training_performed": "TDI heads only; no encoder or inhibition weights were trained or changed",
    }
    td.write_json_exclusive(out_dir / "tdi_fit_manifest.json", manifest)
    return manifest


# ------------------------------------------------------------------ L2 tuning (D038 amendment)
def load_tuning_config(path, expected_sha256: str, base_config_sha256: str) -> dict:
    verify_hash("tuning_config", path, expected_sha256)
    cfg = td.read_json(path)
    grid = cfg.get("l2_grid")
    if not isinstance(grid, list) or len(grid) < 2:
        raise TdiStop("Tuning config needs an l2_grid of at least two values.")
    grid = [float(g) for g in grid]
    if any(g <= 0 for g in grid) or grid != sorted(set(grid)):
        raise TdiStop("l2_grid must be positive, ascending and unique.")
    if 1.0 not in grid:
        raise TdiStop("l2_grid must include the approved 1.0 (reference check).")
    sel = cfg.get("selection", {})
    if sel.get("metric") != "AUPRC" or sel.get("tie_break") != "larger_l2" or sel.get("per_isoform") is not True:
        raise TdiStop("Selection rule must be per-isoform AUPRC with larger-l2 tie break.")
    if cfg.get("base_head_config_sha256") != base_config_sha256:
        raise TdiStop("Tuning config was frozen against a different base head config.")
    return {**cfg, "l2_grid": grid}


def tune_metric_rows(result, grid) -> list:
    member = result["member"]
    rows = []
    for l2 in grid:
        for isoform in ISOFORMS:
            f = result["fitted_grid"][l2][isoform]
            rows.append({
                "cell_index": member["cell_index"], "repetition": member["repetition"],
                "fold": member["fold"], "seed": member["seed"], "isoform": isoform, "l2": l2,
                "n_train": f["n_train"], "n_val": f["n_val"], "n_val_pos": f["n_val_pos"],
                "auprc": f["auprc"], "auroc": f["auroc"],
                "head_converged": f["head_converged"], "head_iterations": f["head_iterations"],
            })
    return rows


def summarize_tuning(rows, grid) -> dict:
    out = {}
    for isoform in ISOFORMS:
        entries = []
        for l2 in grid:
            sel = [r for r in rows if r["isoform"] == isoform and r["l2"] == l2]
            entries.append({
                "l2": l2, "n_members": len(sel),
                "auprc": td.mean_sd([r["auprc"] for r in sel]),
                "auroc": td.mean_sd([r["auroc"] for r in sel]),
                "members_not_converged": sum(1 for r in sel if not r["head_converged"]),
            })
        out[isoform] = entries
    return out


def select_l2(summary) -> dict:
    """Frozen rule: per isoform, highest mean AUPRC over the 150 members; an exact tie goes to the
    larger l2. Stops if any member's AUPRC is undefined. Reports whether the winner is at a grid edge."""
    out = {}
    for isoform, entries in summary.items():
        for e in entries:
            if e["n_members"] != N_MEMBERS or e["auprc"]["n_undefined"] > 0:
                raise TdiStop(f"{isoform} l2={e['l2']}: needs {N_MEMBERS} members with defined AUPRC.")
        best = max(entries, key=lambda e: (e["auprc"]["mean"], e["l2"]))
        out[isoform] = {
            "l2": best["l2"], "mean_auprc_selection_biased": best["auprc"]["mean"],
            "mean_auroc": best["auroc"]["mean"],
            "at_grid_edge": best["l2"] in (entries[0]["l2"], entries[-1]["l2"]),
        }
    return out


def check_reproduces_dev(tune_rows, dev_rows, reference_l2: float = 1.0, tol: float = 1e-9) -> dict:
    """The l2 = 1.0 rows must equal the earlier development-run metrics, member by member."""
    reference = {(int(r["cell_index"]), r["isoform"]): r for r in dev_rows}
    compared, worst = 0, 0.0
    for r in tune_rows:
        if r["l2"] != reference_l2:
            continue
        dev = reference.get((r["cell_index"], r["isoform"]))
        if dev is None:
            raise TdiStop(f"Cell {r['cell_index']} {r['isoform']} is absent from the dev metrics.")
        for key in ("auprc", "auroc"):
            old = dev[key]
            if r[key] is None or old == "":
                if not (r[key] is None and old == ""):
                    raise TdiStop(f"Cell {r['cell_index']} {r['isoform']}: {key} defined in only one run.")
                continue
            worst = max(worst, abs(float(r[key]) - float(old)))
        compared += 1
    result = {"n_compared": compared, "max_abs_diff": worst, "tolerance": tol,
              "reproduced": bool(compared == len(dev_rows) and worst <= tol)}
    return result


def run_tune(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise TdiStop("TDI L2 tuning on the frozen encoders is not authorized.")
    tp = _tp()
    builder = tp.build_member_model if builder is None else builder
    out_dir = new_output_dir(args.out_dir)
    config = load_config(args.config, args.config_sha256)
    tuning = load_tuning_config(args.tuning_config, args.tuning_config_sha256, args.config_sha256)
    grid = tuning["l2_grid"]
    hashes = {
        "config": args.config_sha256, "tuning_config": args.tuning_config_sha256,
        "tdi_train": verify_hash("tdi_train", args.tdi_train, args.tdi_train_sha256),
        "pxr_test": verify_hash("pxr_test", args.pxr_test, args.pxr_test_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
        "dev_metrics": verify_hash("dev_metrics", args.dev_metrics, args.dev_metrics_sha256),
    }
    train_rows = td.read_csv_rows(args.tdi_train)
    pxr_smiles = {r["SMILES"] for r in td.read_csv_rows(args.pxr_test)}
    tables = build_tables(train_rows, pxr_smiles, td.inchikey_full)
    cells = tp.expand_member_cells(args.cells)
    timing_cell = args.timing_only_cell
    if timing_cell is not None:
        if timing_cell not in cells:
            raise TdiStop(f"--timing-only-cell {timing_cell} is not among --cells.")
        members = [tp.verify_cell(args.run_root, args.trial_index, timing_cell)]
    else:
        members = tp.verify_members(args.run_root, args.trial_index, cells)
    ops = tp.load_ops() if ops is None else ops

    if timing_cell is not None:
        started = time.time()
        result = process_member(ops, builder, members[0], args, tables, config, None, grid)
        record = timing_record(result, args.requested_wall_seconds, False)
        record.update({
            "mode": "tune_timing_only", "l2_grid": grid, "accelerator": args.accelerator,
            "hostname": socket.gethostname(), "batch_size": args.batch_size,
            "total_seconds_including_setup": time.time() - started, "input_sha256": hashes,
            "test_file_loaded": False,
        })
        td.write_json_exclusive(out_dir / f"tdi_tune_timing_cell_{timing_cell:03d}.json", record)
        return record

    results = [process_member(ops, builder, m, args, tables, config, None, grid) for m in members]
    rows = [row for r in results for row in tune_metric_rows(r, grid)]
    reproduced = check_reproduces_dev(rows, td.read_csv_rows(args.dev_metrics))
    if not reproduced["reproduced"]:
        raise TdiStop(f"l2 = 1.0 did not reproduce the earlier development metrics: {reproduced}")
    summary = summarize_tuning(rows, grid)
    selection = select_l2(summary)
    td.write_csv_exclusive(out_dir / "tdi_tune_member_metrics.csv", TUNE_COLUMNS, rows)
    manifest = {
        "decision": "D038 (L2 tuning amendment)", "mode": "tune", "n_members": len(results),
        "l2_grid": grid, "input_sha256": hashes, "test_file_loaded": False,
        "script_sha256": td.sha256_file(__file__),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_head.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_data.py"),
        "accelerator": args.accelerator, "hostname": socket.gethostname(),
        "batch_size": args.batch_size, "reference_tolerance": args.reference_tolerance,
        "reference_check_l2_1": reproduced, "summary": summary, "selection": selection,
        "proposed_v2_head_l2": {iso: selection[iso]["l2"] for iso in ISOFORMS},
        "selection_bias_note": SELECTION_BIAS_NOTE,
        "members": [
            {**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
             "seconds": r["timing"]["member_seconds"]} for r in results
        ],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "inhibition_output_untouched": True,
        "outputs": ["tdi_tune_member_metrics.csv"],
    }
    td.write_json_exclusive(out_dir / "tdi_tune_summary.json", manifest)
    return manifest


# ------------------------------------------------------------ head race (D038 amendment)
INCUMBENT = "incumbent_logistic_l2_100"
RACE_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "isoform", "arm",
    "n_train", "n_val", "n_val_pos", "auprc", "auroc", "head_converged", "head_iterations",
)
RACE_BIAS_NOTE = (
    "All race numbers are selection-biased: per isoform the winner is the best of four candidates, "
    "on top of the earlier best-of-six l2 choice. The released-test-file score is the only unbiased "
    "figure, and CYP2D6 test numbers are descriptive (44 positives)."
)


def load_race_config(path, expected_sha256: str) -> dict:
    verify_hash("race_config", path, expected_sha256)
    cfg = td.read_json(path)
    arms = cfg.get("arms")
    if not isinstance(arms, dict) or not arms:
        raise TdiStop("Race config needs arms.")
    for name, spec in arms.items():
        ta.validate_spec(spec)
    order = cfg.get("candidate_order")
    if not isinstance(order, list) or order != [INCUMBENT] + list(arms):
        raise TdiStop(f"candidate_order must be [{INCUMBENT!r}] followed by the arms in order.")
    sel = cfg.get("selection", {})
    if sel.get("metric") != "AUPRC" or sel.get("per_isoform") is not True \
            or sel.get("tie_break") != "earlier_in_candidate_order":
        raise TdiStop("Selection rule must be per-isoform AUPRC with earlier-candidate tie break.")
    inc = cfg.get("incumbent", {})
    if not inc.get("member_metrics_sha256") or float(inc.get("l2", 0)) <= 0:
        raise TdiStop("Race config must name the incumbent metrics file hash and l2.")
    return cfg


def race_metric_rows(result, arms) -> list:
    member = result["member"]
    rows = []
    for arm in arms:
        for isoform in ISOFORMS:
            f = result["fitted_race"][arm][isoform]
            rows.append({
                "cell_index": member["cell_index"], "repetition": member["repetition"],
                "fold": member["fold"], "seed": member["seed"], "isoform": isoform, "arm": arm,
                "n_train": f["n_train"], "n_val": f["n_val"], "n_val_pos": f["n_val_pos"],
                "auprc": f["auprc"], "auroc": f["auroc"],
                "head_converged": f["head_converged"], "head_iterations": f["head_iterations"],
            })
    return rows


def incumbent_rows(tune_rows, l2: float) -> list:
    """The incumbent's per-member rows, read from the tuning member metrics (not rerun)."""
    out = []
    for r in tune_rows:
        if float(r["l2"]) == float(l2):
            out.append({
                "cell_index": int(r["cell_index"]), "isoform": r["isoform"], "arm": INCUMBENT,
                "auprc": None if r["auprc"] == "" else float(r["auprc"]),
                "auroc": None if r["auroc"] == "" else float(r["auroc"]),
            })
    for isoform in ISOFORMS:
        if sum(1 for r in out if r["isoform"] == isoform) != N_MEMBERS:
            raise TdiStop(f"Incumbent rows for {isoform} are not {N_MEMBERS}.")
    return out


def summarize_race(rows, candidates) -> dict:
    out = {}
    for isoform in ISOFORMS:
        out[isoform] = []
        for arm in candidates:
            sel = [r for r in rows if r["isoform"] == isoform and r["arm"] == arm]
            out[isoform].append({
                "arm": arm, "n_members": len(sel),
                "auprc": td.mean_sd([r["auprc"] for r in sel]),
                "auroc": td.mean_sd([r["auroc"] for r in sel]),
            })
    return out


def paired_vs_incumbent(rows, arms) -> dict:
    """Descriptive only: per-member AUPRC difference of each arm against the incumbent."""
    out = {}
    for isoform in ISOFORMS:
        inc = {r["cell_index"]: r["auprc"] for r in rows if r["isoform"] == isoform and r["arm"] == INCUMBENT}
        out[isoform] = {}
        for arm in arms:
            diffs = [r["auprc"] - inc[r["cell_index"]] for r in rows
                     if r["isoform"] == isoform and r["arm"] == arm
                     and r["auprc"] is not None and inc.get(r["cell_index"]) is not None]
            stats = td.mean_sd(diffs)
            stats["members_better"] = sum(1 for d in diffs if d > 0)
            out[isoform][arm] = stats
    return out


def select_race_winner(summary, candidate_order) -> dict:
    """Frozen rule: per isoform, highest mean validation AUPRC over the 150 members among the
    candidates; an exact tie goes to the earlier candidate. Stops on an undefined AUPRC."""
    out = {}
    for isoform, entries in summary.items():
        by_arm = {e["arm"]: e for e in entries}
        for arm in candidate_order:
            e = by_arm[arm]
            if e["n_members"] != N_MEMBERS or e["auprc"]["n_undefined"] > 0:
                raise TdiStop(f"{isoform} {arm}: needs {N_MEMBERS} members with defined AUPRC.")
        best = max(candidate_order, key=lambda a: (by_arm[a]["auprc"]["mean"], -candidate_order.index(a)))
        out[isoform] = {
            "winner": best, "mean_auprc_selection_biased": by_arm[best]["auprc"]["mean"],
            "mean_auroc": by_arm[best]["auroc"]["mean"],
            "all_candidate_means": {a: by_arm[a]["auprc"]["mean"] for a in candidate_order},
            "selection_biased": True,
        }
    return out


def run_race(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise TdiStop("The TDI head race on the frozen encoders is not authorized.")
    tp = _tp()
    builder = tp.build_member_model if builder is None else builder
    out_dir = new_output_dir(args.out_dir)
    config = load_config(args.config, args.config_sha256)
    race = load_race_config(args.race_config, args.race_config_sha256)
    arms = race["arms"]
    hashes = {
        "config": args.config_sha256, "race_config": args.race_config_sha256,
        "tdi_train": verify_hash("tdi_train", args.tdi_train, args.tdi_train_sha256),
        "pxr_test": verify_hash("pxr_test", args.pxr_test, args.pxr_test_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
        "incumbent_member_metrics": verify_hash(
            "incumbent_member_metrics", args.incumbent_metrics, race["incumbent"]["member_metrics_sha256"]),
    }
    incumbent = incumbent_rows(td.read_csv_rows(args.incumbent_metrics), race["incumbent"]["l2"])
    train_rows = td.read_csv_rows(args.tdi_train)
    pxr_smiles = {r["SMILES"] for r in td.read_csv_rows(args.pxr_test)}
    tables = build_tables(train_rows, pxr_smiles, td.inchikey_full)
    cells = tp.expand_member_cells(args.cells)
    timing_cell = args.timing_only_cell
    if timing_cell is not None:
        if timing_cell not in cells:
            raise TdiStop(f"--timing-only-cell {timing_cell} is not among --cells.")
        members = [tp.verify_cell(args.run_root, args.trial_index, timing_cell)]
    else:
        members = tp.verify_members(args.run_root, args.trial_index, cells)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    import lightgbm

    if timing_cell is not None:
        started = time.time()
        result = process_member(ops, builder, members[0], args, tables, config, None,
                                race_arms=arms, fp_lookup=fp_lookup)
        record = timing_record(result, args.requested_wall_seconds, False)
        record.update({
            "mode": "race_timing_only", "arms": list(arms), "lgbm_threads": args.lgbm_threads,
            "lightgbm_version": lightgbm.__version__, "accelerator": args.accelerator,
            "hostname": socket.gethostname(), "batch_size": args.batch_size,
            "total_seconds_including_setup": time.time() - started, "input_sha256": hashes,
            "test_file_loaded": False,
        })
        td.write_json_exclusive(out_dir / f"tdi_race_timing_cell_{timing_cell:03d}.json", record)
        return record

    results = [
        process_member(ops, builder, m, args, tables, config, None, race_arms=arms, fp_lookup=fp_lookup)
        for m in members
    ]
    rows = [row for r in results for row in race_metric_rows(r, arms)]
    candidates = [INCUMBENT] + list(arms)
    summary = summarize_race(rows + incumbent, candidates)
    selection = select_race_winner(summary, race["candidate_order"])
    td.write_csv_exclusive(out_dir / "tdi_race_member_metrics.csv", RACE_COLUMNS, rows)
    winner_specs = {}
    for iso in ISOFORMS:
        win = selection[iso]["winner"]
        winner_specs[iso] = (
            {"kind": "logistic", "l2": float(race["incumbent"]["l2"]), "class_weight": None}
            if win == INCUMBENT else arms[win]
        )
    manifest = {
        "decision": "D038 (head race amendment)", "mode": "race", "n_members": len(results),
        "arms": arms, "candidate_order": candidates, "input_sha256": hashes,
        "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_head.py"),
        "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_data.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "accelerator": args.accelerator, "hostname": socket.gethostname(),
        "batch_size": args.batch_size, "reference_tolerance": args.reference_tolerance,
        "summary": summary, "paired_vs_incumbent": paired_vs_incumbent(rows + incumbent, list(arms)),
        "selection": selection, "proposed_head_specs": winner_specs,
        "selection_bias_note": RACE_BIAS_NOTE,
        "members": [
            {**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
             "seconds": r["timing"]["member_seconds"]} for r in results
        ],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "inhibition_output_untouched": True, "outputs": ["tdi_race_member_metrics.csv"],
    }
    td.write_json_exclusive(out_dir / "tdi_race_summary.json", manifest)
    return manifest


# ---------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    def common(p):
        for name in ("config", "config-sha256", "tdi-train", "tdi-train-sha256", "pxr-test",
                     "pxr-test-sha256", "split-manifest-root", "out-dir"):
            p.add_argument(f"--{name}", required=True)

    prep = sub.add_parser("prep", help="label tables, purge flags, split sizes; no model")
    common(prep)

    fit = sub.add_parser("fit", help="frozen-encoder TDI heads over the 150 members")
    common(fit)
    for name in ("run-root", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                 "reference-dir", "executor-source-dir", "executor-source-sha256", "cells"):
        fit.add_argument(f"--{name}", required=True)
    fit.add_argument("--trial-index", required=True, type=int)
    fit.add_argument("--reference-tolerance", required=True, type=float)
    fit.add_argument("--batch-size", required=True, type=int)
    fit.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    fit.add_argument("--authorize-inference", action="store_true")
    fit.add_argument("--timing-only-cell", type=int, default=None)
    fit.add_argument("--requested-wall-seconds", type=float, default=None)
    fit.add_argument("--score-test", action="store_true")
    fit.add_argument("--authorize-test-scoring", action="store_true")
    fit.add_argument("--tdi-test", default=None)
    fit.add_argument("--tdi-test-sha256", default=None)

    tune = sub.add_parser("tune", help="L2 tuning on the development matrix only (D038 amendment)")
    common(tune)
    for name in ("run-root", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                 "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "tuning-config", "tuning-config-sha256", "dev-metrics", "dev-metrics-sha256"):
        tune.add_argument(f"--{name}", required=True)
    tune.add_argument("--trial-index", required=True, type=int)
    tune.add_argument("--reference-tolerance", required=True, type=float)
    tune.add_argument("--batch-size", required=True, type=int)
    tune.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    tune.add_argument("--authorize-inference", action="store_true")
    tune.add_argument("--timing-only-cell", type=int, default=None)
    tune.add_argument("--requested-wall-seconds", type=float, default=None)
    fit.add_argument("--lgbm-threads", type=int, default=None)

    race = sub.add_parser("race", help="three-arm head race on the development matrix only (D038 amendment)")
    common(race)
    for name in ("run-root", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                 "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "race-config", "race-config-sha256", "incumbent-metrics"):
        race.add_argument(f"--{name}", required=True)
    race.add_argument("--trial-index", required=True, type=int)
    race.add_argument("--reference-tolerance", required=True, type=float)
    race.add_argument("--batch-size", required=True, type=int)
    race.add_argument("--lgbm-threads", required=True, type=int)
    race.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    race.add_argument("--authorize-inference", action="store_true")
    race.add_argument("--timing-only-cell", type=int, default=None)
    race.add_argument("--requested-wall-seconds", type=float, default=None)
    args = parser.parse_args(argv)

    if args.mode == "prep":
        report = run_prep(args)
        print(json.dumps({"isoforms": report["isoforms"], "outside_pool": report["paired_outside_pinned_pool"]}))
        return 0
    prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    if args.mode == "race":
        result = run_race(args)
        print(json.dumps(result.get("selection", result), default=str))
        return 0
    if args.mode == "tune":
        result = run_tune(args)
        print(json.dumps(result.get("selection", result), default=str))
        return 0
    summary = run_fit(args)
    print(json.dumps(summary.get("summary", summary), default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
