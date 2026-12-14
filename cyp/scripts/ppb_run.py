"""Plasma protein binding head: split, development-matrix regression race and sealed test (D059, Tripwire-CYP-016).

Subcommands
  split  No model. Reads the pinned PPBR_AstraZeneca file, keeps the human rows, applies the D059 hygiene and the
         D055 scaffold-grouped split (sealed test holdout plus a 5 x 5 development matrix) and writes the dev and
         test structure tables, fold assignments and a report. Stops if any development validation fold is empty.
  race   Development matrix only. For each of the 75 members it takes the frozen updated-T121 encoder of the
         matching cell (reference gate, state hash before and after), embeds the development structures and fits
         A (ridge grid on the embedding), B (LightGBM regression on ECFP4), C (LightGBM regression on the embedding)
         and D (regression head on the embedding). The target is log10(fu). The winner is the arm with the lowest
         mean validation MAE on the log10 fu scale; an exact tie goes to the earlier arm in the order A, B, C, D.
         Never takes a test path and never loads the test table. There is no fine-tune challenger and no trigger.
  test   Separate, explicitly authorized step. Scores the sealed test table once with the frozen winner as a
         75-member ensemble mean (mean of the members' log10 fu predictions).

No defaults for paths, tolerances or accelerators. Every output goes into a new, empty directory. The scientific
constants live in the frozen config, whose SHA-256 is required on the command line. The member machinery (encoder
build, reference gate, embedding, member selection) is `sub_run`'s, unchanged.
"""
from __future__ import annotations

import argparse
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import ppb_data as pd  # noqa: E402
import ppb_head as ph  # noqa: E402
import sub_data as sd  # noqa: E402
import sub_head as sh  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

PpbStop = sr.SubStop
CANDIDATES = ("A", "B", "C", "D")

METRIC_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "arm", "n_train", "n_val", "mae", "rmse", "r2", "spearman", "bias",
    "mae_fu", "median_fold_error", "geometric_mean_fold_error", "n_val_ceiling", "mae_excl_ceiling",
    "n_val_excl_pool", "mae_excl_pool", "mae_train_mean_baseline", "detail",
)
PRED_COLUMNS = ("cell_index", "arm", "ik", "pb", "y", "p")
BIN_COLUMNS = ("arm", "bin", "n", "mae_log10fu", "bias_log10fu", "mae_fu", "median_fold_error",
               "geometric_mean_fold_error", "max_fold_error")
BIAS_NOTE = (
    "All development-matrix numbers are selection-biased (best l2 of the grid for arm A and best of four arms). "
    "The sealed test score is the unbiased figure."
)
SD_NOTE = "SDs are descriptive across members; folds overlap, so they are not independent-sample intervals."
BIN_NOTE = ("Bins are reporting-only, on the measured percent bound, and are not decision cutoffs. In the race each "
            "development structure appears once per member that held it out (15 times).")

verify_hash = sr.verify_hash
arm_of = sr.arm_of


def load_config(path, expected_sha256: str) -> dict:
    sr.verify_hash("config", path, expected_sha256)
    cfg = td.read_json(path)
    for key in ("sources", "target", "split", "members", "arms", "shared_head", "selection", "reporting"):
        if key not in cfg:
            raise PpbStop(f"Config is missing '{key}'.")
    if tuple(cfg["selection"]["candidate_order"]) != CANDIDATES:
        raise PpbStop("Config candidate_order must be A, B, C, D.")
    if cfg["selection"]["metric"] != "mae_log10_fu":
        raise PpbStop("Config selection metric must be mae_log10_fu.")
    if cfg["target"]["transform"] != "log10_fu":
        raise PpbStop("Config target transform must be log10_fu.")
    if "fine_tune_trigger" in cfg or "fine_tune_challenger" in cfg:
        raise PpbStop("The PPB config carries no fine-tune challenger or trigger (D059).")
    sh.validate_cfg(cfg["shared_head"])
    for name in ("B", "C"):
        ta.validate_spec({"kind": cfg["arms"][name]["kind"], "params": cfg["arms"][name]["params"]})
        if cfg["arms"][name]["params"].get("objective") != "regression":
            raise PpbStop(f"Arm {name} must use objective 'regression'.")
    if not cfg["arms"]["A"]["l2_grid"]:
        raise PpbStop("Arm A needs an l2 grid.")
    edges = cfg["reporting"]["bins_percent_bound"]
    if list(edges) != sorted(edges) or len(edges) < 1:
        raise PpbStop("Reporting bin edges must be ascending.")
    return cfg


def arm_labels(cfg) -> list:
    """Every fitted (arm, hyperparameter) label: A@<l2> for each l2, then B, C, D."""
    return [f"A@{l2:g}" for l2 in cfg["arms"]["A"]["l2_grid"]] + ["B", "C", "D"]


def y_of(structs) -> np.ndarray:
    return np.array([s["labels"][pd.ENDPOINT] for s in structs], dtype=np.float64)


# ------------------------------------------------------------------------------ split mode
def render_split_markdown(report: dict) -> str:
    s = report["ppb"]
    lines = ["# PPB split report (D059, Tripwire-CYP-016)", "",
             f"Structures {report['n_structures']}, compounds {report['n_compounds']} (InChIKey connectivity), "
             f"groups {report['n_groups']}; test {report['n_test_compounds']} compounds, development "
             f"{report['n_dev_compounds']}.", "",
             f"- source rows: {s['source_rows']}; by species: {s['by_species']}; non-human dropped: {s['non_human_dropped']}",
             f"- human rows kept as structures: {s['kept']['n']} (ceiling rows {s['kept']['ceiling']})"]
    for reason, c in sorted(s["drops"].items()):
        lines.append(f"  - {reason}: {c['n']} rows")
    for part in ("dev", "test"):
        c = s["by_part"].get(part, {"n": 0, "ceiling": 0, "in_pool": 0})
        lines.append(f"- {part}: {c['n']} structures (ceiling {c['ceiling']}, in inhibition pool {c['in_pool']})")
    f = s["fold_support"]
    lines += [f"- development validation folds (25): n {f['n_min']} to {f['n_max']}", "",
              "Inhibition-pool overlap (compounds, by connectivity block): "
              f"development {report['pool_overlap']['dev']}, test {report['pool_overlap']['test']}.", "",
              "No label-based stratification or balancing was used.", ""]
    return "\n".join(lines)


def run_split(args) -> dict:
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    hashes = {"config": args.config_sha256}
    src = cfg["sources"]["ppb"]
    path = Path(args.ppb_dir) / src["file"]
    hashes["source_ppb"] = verify_hash("source ppb", path, src["sha256"])
    rows, counts = pd.read_ppb_rows(path, cfg["target"]["defined_range_percent_bound"])
    if counts["source_rows"] != src["rows"] or counts["by_species"].get(pd.HUMAN) != src["human_rows"]:
        raise PpbStop(f"Source row counts {counts} differ from the pinned {src['rows']} / {src['human_rows']} human.")
    kept, drops = pd.build_table(rows)
    pool_cfg = cfg["pool_overlap_reference"]
    hashes["pool"] = verify_hash("pool", args.pool_csv, pool_cfg["sha256"])
    pool_ik14 = set()
    for row in td.read_csv_rows(args.pool_csv):
        info = sd.structure_info(row["SMILES"])
        if info is not None:
            pool_ik14.add(info["ik14"])
    structures, compounds = pd.build_structures(kept, pool_ik14, cfg["target"]["ceiling_percent_bound"])
    sp = cfg["split"]
    test_ids = sd.assign_test(compounds, sp["test_fraction"], sp["large_group_min"], sp["test_seed"])
    dev_ids = set(compounds) - test_ids
    part_of = {cid: ("test" if cid in test_ids else "dev") for cid in compounds}
    folds = sd.assign_dev_folds(compounds, dev_ids, sp["dev_folds"], sp["dev_repetitions"], sp["dev_fold_seed_base"])
    dev_structs = [s for s in structures if s["compound_id"] in dev_ids]
    test_structs = [s for s in structures if s["compound_id"] in test_ids]
    support_rows = pd.fold_support(dev_structs, folds, sp["dev_folds"])
    bad = pd.check_fold_support(support_rows)
    if bad:
        raise PpbStop(f"{len(bad)} development validation folds are empty: {bad[:5]}")
    report = {
        "decision": "D059", "mode": "split", "input_sha256": hashes,
        "n_structures": len(structures), "n_compounds": len(compounds),
        "n_groups": len({c["group"] for c in compounds.values()}),
        "n_test_compounds": len(test_ids), "n_dev_compounds": len(dev_ids),
        "pool_overlap": {"dev": sum(compounds[c]["in_pool"] for c in dev_ids),
                         "test": sum(compounds[c]["in_pool"] for c in test_ids)},
        "no_label_balancing": True,
        "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_data.py"),
        "sub_data_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_data.py"),
        "hostname": socket.gethostname(),
        "ppb": {
            **counts, "drops": drops,
            "kept": {"n": len(kept), "ceiling": sum(s["ceiling"] for s in structures)},
            "by_part": pd.part_support(structures, part_of),
            "fold_support": {"n_min": min(r["validation"] for r in support_rows),
                             "n_max": max(r["validation"] for r in support_rows)},
        },
    }
    td.write_csv_exclusive(out_dir / "structures_dev.csv", pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in dev_structs])
    td.write_csv_exclusive(out_dir / "structures_test.csv", pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in test_structs])
    td.write_csv_exclusive(
        out_dir / "dev_fold_assignments.csv", pd.FOLD_COLUMNS,
        [{"repetition": rep, "compound_id": cid, "fold": fold}
         for rep, assignment in sorted(folds.items()) for cid, fold in sorted(assignment.items())])
    td.write_csv_exclusive(
        out_dir / "compounds.csv", pd.COMPOUND_COLUMNS,
        [{"compound_id": cid, "group": c["group"], "part": part_of[cid],
          "n_structures": len(c["structures"]), "in_pool": c["in_pool"]} for cid, c in sorted(compounds.items())])
    td.write_csv_exclusive(out_dir / "dev_fold_support.csv", ("repetition", "fold", "validation", "validation_ceiling"), support_rows)
    td.write_json_exclusive(out_dir / "split_report.json", report)
    with open(out_dir / "split_report.md", "x") as handle:
        handle.write(render_split_markdown(report))
    report["output_sha256"] = {n: td.sha256_file(out_dir / n) for n in (
        "structures_dev.csv", "structures_test.csv", "dev_fold_assignments.csv", "compounds.csv")}
    with open(out_dir / "SHA256SUMS", "x") as handle:
        for name, digest in report["output_sha256"].items():
            handle.write(f"{digest}  {name}\n")
    return report


# ---------------------------------------------------------------------- member machinery
def fit_member(cfg, member, train, eval_sets, emb_lookup, fp_lookup, n_jobs, torch_threads,
               only=None, compounds=None) -> dict:
    """Fit the requested arm labels on one member's training fold (all labels by default).

    Returns {label: {"info": {...}, "pred": {set name: array over that set's structures}}}.
    """
    labels = arm_labels(cfg)
    wanted = set(labels) if only is None else {only}
    seed = member["seed"]
    y = y_of(train)
    out = {}

    def features(kind, structs):
        smiles = [s["SMILES"] for s in structs]
        lookup = fp_lookup if kind == "morgan" else emb_lookup
        return lookup(smiles) if smiles else np.empty((0, 0))

    for lab in [l for l in labels if arm_of(l) in ("A", "B", "C") and l in wanted]:
        arm = arm_of(lab)
        if arm == "A":
            head, kind, detail = ph.fit_ridge(features("embedding", train), y, float(lab.split("@")[1])), "embedding", "ridge"
        else:
            kind = "morgan" if cfg["arms"][arm]["kind"] == "lgbm_morgan" else "embedding"
            head = ph.fit_lgbm_regressor(cfg["arms"][arm]["params"], features(kind, train), y, seed, n_jobs)
            detail = f"trees={head['iterations']}"
        out[lab] = {"info": {"n_train": len(train), "detail": detail},
                    "pred": {name: head["predict"](features(kind, structs)) if structs else np.empty(0)
                             for name, structs in eval_sets.items()}}
    if "D" in wanted:
        head_cfg = cfg["shared_head"]
        inner = sd.inner_split(compounds, {s["compound_id"] for s in train}, head_cfg["inner_validation_fraction"], seed)
        fit_s = [s for s in train if s["compound_id"] not in inner]
        in_s = [s for s in train if s["compound_id"] in inner]
        if not fit_s or not in_s:
            raise PpbStop("Head: empty fit or inner-validation set.")
        fitted = ph.fit_ppb_head(features("embedding", fit_s), y_of(fit_s), features("embedding", in_s),
                                 y_of(in_s), head_cfg, seed, torch_threads)
        out["D"] = {"info": {"n_train": len(train),
                             "detail": f"best_epoch={fitted['best_epoch']};epochs_run={fitted['epochs_run']}"},
                    "pred": {name: fitted["predict"](features("embedding", structs)) if structs else np.empty(0)
                             for name, structs in eval_sets.items()}}
    return out


def metric_row(member, lab, info, val, p, train_mean) -> dict:
    y = y_of(val)
    reg, fu = pd.regression_metrics(y, p), pd.fu_metrics(y, p)
    ceil = np.array([s["ceiling"] == 1 for s in val], dtype=bool)
    pool = np.array([s["in_pool"] == 1 for s in val], dtype=bool)
    mae_nc = pd.regression_metrics(y[~ceil], p[~ceil])["mae"] if (~ceil).any() else None
    mae_np = pd.regression_metrics(y[~pool], p[~pool])["mae"] if (~pool).any() else None
    return {
        "cell_index": member["cell_index"], "repetition": member["repetition"], "fold": member["fold"],
        "seed": member["seed"], "arm": lab, "n_train": info["n_train"], "n_val": reg["n"], "mae": reg["mae"],
        "rmse": reg["rmse"], "r2": reg["r2"], "spearman": reg["spearman"], "bias": reg["bias"],
        "mae_fu": fu["mae_fu"], "median_fold_error": fu["median_fold_error"],
        "geometric_mean_fold_error": fu["geometric_mean_fold_error"],
        "n_val_ceiling": int(ceil.sum()), "mae_excl_ceiling": mae_nc,
        "n_val_excl_pool": int((~pool).sum()), "mae_excl_pool": mae_np,
        "mae_train_mean_baseline": float(np.mean(np.abs(y - train_mean))), "detail": info["detail"],
    }


# --------------------------------------------------------------------- race summary (pure)
SUMMARY_FIELDS = ("mae", "rmse", "r2", "spearman", "bias", "mae_fu", "median_fold_error",
                  "geometric_mean_fold_error", "mae_excl_ceiling", "mae_excl_pool", "mae_train_mean_baseline")


def summarize(rows, cfg) -> dict:
    """Per candidate: mean over members of every reported metric. Arm A reports its best l2 (lowest mean MAE,
    exact tie to the larger l2). Stops on an undefined MAE or a wrong member count."""
    n_members = cfg["members"]["n_members"]
    entry, l2_means = {}, {}

    def block(sel, lab):
        stats = {f: td.mean_sd([r[f] for r in sel]) for f in SUMMARY_FIELDS}
        if stats["mae"]["n_undefined"] > 0:
            raise PpbStop(f"{lab}: undefined MAE in {stats['mae']['n_undefined']} members.")
        return dict(stats, label=lab)

    for lab in arm_labels(cfg):
        sel = [r for r in rows if r["arm"] == lab]
        if len(sel) != n_members:
            raise PpbStop(f"{lab}: {len(sel)} members, expected {n_members}.")
        if arm_of(lab) == "A":
            l2_means[float(lab.split("@")[1])] = block(sel, lab)
        else:
            entry[lab] = block(sel, lab)
    best_l2 = min(l2_means, key=lambda v: (l2_means[v]["mae"]["mean"], -v))
    entry["A"] = dict(l2_means[best_l2], l2=best_l2,
                      all_l2_mean_mae={f"{k:g}": v["mae"]["mean"] for k, v in sorted(l2_means.items())},
                      at_grid_edge=best_l2 in (min(l2_means), max(l2_means)))
    return entry


def select_winner(summary, cfg) -> dict:
    order = list(cfg["selection"]["candidate_order"])
    best = min(order, key=lambda a: (summary[a]["mae"]["mean"], order.index(a)))
    return {"winner": best, "label": summary[best]["label"],
            "mean_mae_log10_fu_selection_biased": summary[best]["mae"]["mean"],
            "mean_train_mean_baseline_mae": summary[best]["mae_train_mean_baseline"]["mean"],
            "all_candidate_mean_mae": {a: summary[a]["mae"]["mean"] for a in order}, "selection_biased": True}


def paired_vs_a(rows, summary) -> dict:
    """Per-member MAE difference (arm minus A at its best l2); negative means the arm is better."""
    base = {r["cell_index"]: r["mae"] for r in rows if r["arm"] == summary["A"]["label"]}
    out = {}
    for arm in ("B", "C", "D"):
        diffs = [r["mae"] - base[r["cell_index"]] for r in rows if r["arm"] == arm]
        stats = td.mean_sd(diffs)
        stats["members_better"] = sum(1 for d in diffs if d < 0)
        out[arm] = stats
    return out


def pooled_bin_rows(pred_rows, labels, edges) -> list:
    """Bin report per arm label over all member-structure validation predictions."""
    out = []
    for lab in labels:
        sel = [r for r in pred_rows if r["arm"] == lab]
        pb = np.array([float(r["pb"]) for r in sel])
        y = np.array([float(r["y"]) for r in sel])
        p = np.array([float(r["p"]) for r in sel])
        for row in pd.bin_report(pb, y, p, edges):
            out.append(dict(arm=lab, **row))
    return out


# ------------------------------------------------------------------------------ run setup
def load_dev(args, cfg):
    hashes = {
        "config": args.config_sha256,
        "structures_dev": verify_hash("structures_dev", Path(args.ppb_split_dir) / "structures_dev.csv", args.structures_dev_sha256),
        "dev_fold_assignments": verify_hash("dev_fold_assignments", Path(args.ppb_split_dir) / "dev_fold_assignments.csv", args.folds_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    dev = pd.read_structures(Path(args.ppb_split_dir) / "structures_dev.csv")
    folds = sd.read_folds(Path(args.ppb_split_dir) / "dev_fold_assignments.csv")
    reps = cfg["split"]["dev_repetitions"]
    if set(folds) != set(range(1, reps + 1)):
        raise PpbStop("Fold assignments do not cover the configured repetitions.")
    for rep, assignment in folds.items():
        if {s["compound_id"] for s in dev} != set(assignment):
            raise PpbStop(f"Repetition {rep}: fold assignments do not match the development compounds.")
    return dev, folds, hashes


def run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, extra=None, only=None):
    structures = list(dev) + (list(extra) if extra else [])
    ordered = sorted({s["SMILES"] for s in structures})
    emb = sr.embed_member(ops, builder, member, args, ordered, tp)
    train, val = sr.split_by_fold(dev, folds, member)
    eval_sets = {"test": list(extra)} if extra is not None else {"val": val}
    t3 = time.time()
    fitted = fit_member(cfg, member, train, eval_sets, sr.make_lookup(ordered, emb["matrix"]), fp_lookup,
                        args.lgbm_threads, args.torch_threads, only=only, compounds=compounds)
    emb["timing"]["head_seconds"] = time.time() - t3
    emb["timing"]["member_seconds"] = time.time() - emb["t0"]
    return {"member": member, "gate": emb["gate"], "timing": emb["timing"], "state_sha256": emb["state_sha256"],
            "embedding_dim": int(emb["matrix"].shape[1]), "n_embedded": len(ordered),
            "fitted": fitted, "train": train, "val": val, "test": list(extra) if extra else None}


# -------------------------------------------------------------------------------- race mode
def run_race(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PpbStop("The PPB race on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    compounds = sr.compounds_from(dev)
    members = sr.select_members(args, cfg, tp)
    if args.timing_only_cell is not None:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise PpbStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    import lightgbm

    results, started = [], time.time()
    for member in members:
        results.append(run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup))
    if args.timing_only_cell is not None:
        r = results[0]
        n = cfg["members"]["n_members"]
        record = {
            "mode": "race_timing_only", "decision": "D059", "cell_index": r["member"]["cell_index"],
            "timing": r["timing"], "per_member_seconds": r["timing"]["member_seconds"], "n_members": n,
            "extrapolated_total_seconds": r["timing"]["member_seconds"] * n,
            "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
            "requested_wall_seconds": args.requested_wall_seconds, "gate": r["gate"],
            "state_sha256": r["state_sha256"], "embedding_dim": r["embedding_dim"], "n_embedded": r["n_embedded"],
            "lgbm_threads": args.lgbm_threads, "torch_threads": args.torch_threads,
            "lightgbm_version": lightgbm.__version__, "accelerator": args.accelerator,
            "hostname": socket.gethostname(), "batch_size": args.batch_size,
            "total_seconds_including_setup": time.time() - started, "input_sha256": hashes,
            "test_file_loaded": False,
        }
        if args.requested_wall_seconds is not None:
            record["extrapolated_fraction_of_requested_wall"] = record["extrapolated_total_seconds"] / args.requested_wall_seconds
            record["fits_requested_wall"] = bool(record["extrapolated_total_seconds"] < args.requested_wall_seconds)
        td.write_json_exclusive(out_dir / f"ppb_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    rows, preds = [], []
    for r in results:
        train_mean = float(np.mean(y_of(r["train"])))
        for lab, f in sorted(r["fitted"].items()):
            rows.append(metric_row(r["member"], lab, f["info"], r["val"], f["pred"]["val"], train_mean))
            for s, p in zip(r["val"], f["pred"]["val"]):
                preds.append({"cell_index": r["member"]["cell_index"], "arm": lab, "ik": s["ik"],
                              "pb": repr(s["pb"]), "y": f"{s['labels'][pd.ENDPOINT]:.8f}", "p": f"{p:.8f}"})
    summary = summarize(rows, cfg)
    selection = select_winner(summary, cfg)
    candidate_labels = [summary[a]["label"] for a in CANDIDATES]
    bins = pooled_bin_rows(preds, candidate_labels, cfg["reporting"]["bins_percent_bound"])
    td.write_csv_exclusive(out_dir / "ppb_race_member_metrics.csv", METRIC_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "ppb_race_val_predictions.csv", PRED_COLUMNS, preds)
    td.write_csv_exclusive(out_dir / "ppb_race_bin_report.csv", BIN_COLUMNS, bins)
    manifest = {
        "decision": "D059", "mode": "race", "n_members": len(results), "input_sha256": hashes,
        "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_head.py"),
        "sub_head_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_head.py"),
        "sub_run_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_run.py"),
        "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "torch_threads": args.torch_threads, "accelerator": args.accelerator,
        "hostname": socket.gethostname(), "batch_size": args.batch_size,
        "reference_tolerance": args.reference_tolerance, "summary": summary, "selection": selection,
        "paired_vs_arm_a": paired_vs_a(rows, summary), "bin_note": BIN_NOTE,
        "bias_note": BIAS_NOTE, "sd_note": SD_NOTE,
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
                     "seconds": r["timing"]["member_seconds"]} for r in results],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "inhibition_output_untouched": True,
        "outputs": ["ppb_race_member_metrics.csv", "ppb_race_val_predictions.csv", "ppb_race_bin_report.csv"],
    }
    td.write_json_exclusive(out_dir / "ppb_race_summary.json", manifest)
    return manifest


# -------------------------------------------------------------------------------- test mode
def load_winners(path, expected_sha256: str, cfg) -> dict:
    """The frozen winners config: winning arm label, arm-to-model mapping and race provenance."""
    verify_hash("winners_config", path, expected_sha256)
    raw = td.read_json(path)
    for key in ("race", "winner", "arm_to_model"):
        if key not in raw:
            raise PpbStop(f"The winners config is missing '{key}'.")
    if raw["winner"] not in set(arm_labels(cfg)):
        raise PpbStop(f"Winner {raw['winner']!r} is not one of {arm_labels(cfg)}.")
    if set(raw["arm_to_model"]) != set(CANDIDATES) or not all(str(v).strip() for v in raw["arm_to_model"].values()):
        raise PpbStop("arm_to_model must name a model for each of A, B, C, D.")
    return raw


def score_test(test, mean_p, stack, edges) -> dict:
    y = y_of(test)
    pb = np.array([s["pb"] for s in test])
    ceil = np.array([s["ceiling"] == 1 for s in test], dtype=bool)
    pool = np.array([s["in_pool"] == 1 for s in test], dtype=bool)
    members = [pd.regression_metrics(y, stack[i]) for i in range(stack.shape[0])]
    return {
        "ensemble": pd.regression_metrics(y, mean_p), "ensemble_fu": pd.fu_metrics(y, mean_p),
        "ensemble_excl_ceiling": pd.regression_metrics(y[~ceil], mean_p[~ceil]) if (~ceil).any() else None,
        "ensemble_excl_pool_overlap": pd.regression_metrics(y[~pool], mean_p[~pool]) if (~pool).any() else None,
        "by_measured_percent_bound": pd.bin_report(pb, y, mean_p, edges),
        "member_mae": td.mean_sd([m["mae"] for m in members]),
        "member_spearman": td.mean_sd([m["spearman"] for m in members]),
    }


def run_test(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PpbStop("Scoring on the frozen encoders is not authorized.")
    if args.authorize_test_scoring is not True:
        raise PpbStop("Scoring the sealed test partition needs --authorize-test-scoring.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    winners = load_winners(args.winners_config, args.winners_config_sha256, cfg)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    hashes["winners_config"] = args.winners_config_sha256
    hashes["structures_test"] = verify_hash("structures_test", args.structures_test, args.structures_test_sha256)
    test = pd.read_structures(args.structures_test)
    compounds = sr.compounds_from(dev)
    members = sr.select_members(args, cfg, tp)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    winner = winners["winner"]
    stack, results = [], []
    for member in members:
        r = run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, extra=test, only=winner)
        results.append(r)
        stack.append(r["fitted"][winner]["pred"]["test"])
    stack = np.stack(stack, axis=0)
    mean_p = stack.mean(axis=0)
    summary = {"winner": winner, "model": winners["arm_to_model"][arm_of(winner)],
               "ensemble_rule": "mean of the 75 members' log10 fu predictions",
               "dev_mean_baseline_mae": float(np.mean(np.abs(y_of(test) - np.mean(y_of(dev))))),
               **score_test(test, mean_p, stack, cfg["reporting"]["bins_percent_bound"])}
    td.write_csv_exclusive(out_dir / "ppb_test_ensemble.csv", ("ik", "pb", "y", "in_pool", "ceiling", "p_mean"),
                           [{"ik": s["ik"], "pb": repr(s["pb"]), "y": f"{s['labels'][pd.ENDPOINT]:.8f}",
                             "in_pool": s["in_pool"], "ceiling": s["ceiling"], "p_mean": f"{p:.8f}"}
                            for s, p in zip(test, mean_p)])
    with open(out_dir / "ppb_test_member_preds.npy", "xb") as handle:
        np.save(handle, stack)
    manifest = {
        "decision": "D059", "mode": "test", "n_members": len(results), "input_sha256": hashes,
        "winner": winner, "script_sha256": td.sha256_file(__file__), "summary": summary,
        "hostname": socket.gethostname(),
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"]} for r in results],
        "note": "scored once with the winner frozen from development data alone; 75-member ensemble mean",
        "outputs": ["ppb_test_ensemble.csv", "ppb_test_member_preds.npy"],
    }
    td.write_json_exclusive(out_dir / "ppb_test_summary.json", manifest)
    return manifest


# ---------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    split = sub.add_parser("split", help="hygiene and scaffold-grouped split; no model")
    for name in ("config", "config-sha256", "ppb-dir", "pool-csv", "out-dir"):
        split.add_argument(f"--{name}", required=True)

    def model_args(p):
        for name in ("config", "config-sha256", "ppb-split-dir", "structures-dev-sha256", "folds-sha256",
                     "run-root", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                     "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                     "split-manifest-root", "out-dir"):
            p.add_argument(f"--{name}", required=True)
        p.add_argument("--trial-index", required=True, type=int)
        p.add_argument("--reference-tolerance", required=True, type=float)
        p.add_argument("--batch-size", required=True, type=int)
        p.add_argument("--lgbm-threads", required=True, type=int)
        p.add_argument("--torch-threads", required=True, type=int)
        p.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
        p.add_argument("--authorize-inference", action="store_true")

    race = sub.add_parser("race", help="four-arm regression race on the development matrix only")
    model_args(race)
    race.add_argument("--timing-only-cell", type=int, default=None)
    race.add_argument("--requested-wall-seconds", type=float, default=None)

    test = sub.add_parser("test", help="sealed test scoring with the frozen winner (separate authorized step)")
    model_args(test)
    for name in ("winners-config", "winners-config-sha256", "structures-test", "structures-test-sha256"):
        test.add_argument(f"--{name}", required=True)
    test.add_argument("--authorize-test-scoring", action="store_true")
    args = parser.parse_args(argv)

    if args.mode == "split":
        report = run_split(args)
        print(json.dumps({"ppb": report["ppb"], "output_sha256": report["output_sha256"]}, default=str))
        return 0
    if args.mode == "race":
        result = run_race(args)
        print(json.dumps({"selection": result["selection"]} if "selection" in result else result, default=str))
        return 0
    result = run_test(args)
    print(json.dumps(result["summary"], default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
