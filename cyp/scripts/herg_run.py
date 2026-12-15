"""hERG blocker head: split, development-matrix race, cutoff table and sealed scoring (D068, Tripwire-hERG-001).

Subcommands
  split      No model. Reads the pinned Karim hERG file and its partition table, applies the D055 hygiene and the
             D055 scaffold-grouped split to the training block only (sealed internal holdout plus a 5 x 5
             development matrix), and hygiene-checks the three external test sets, which stay separate and
             sealed. Attaches the report-only assay-class slice. Stops if any development validation fold lacks a
             class.
  race       Development matrix only. For each of the 75 members it takes the frozen updated-T121 encoder of the
             matching cell (reference gate, state hash before and after), embeds the development structures and
             fits A (balanced-weight L2 logistic grid on the embedding), B (LightGBM on ECFP4), C (LightGBM on
             the embedding) and D (single-output head on the embedding). The winner is the arm with the highest
             mean validation AUPRC; an exact tie goes to the earlier arm in the order A, B, C, D. Slices are
             report-only. Never takes a sealed path and never loads a sealed table.
  threshold  No model, no sealed partition. From the race's validation predictions, scores each development
             structure as the mean over the members that held it out and writes the full threshold table. Only
             when a precision floor, a minimum flagged count and a decision reference are all given does it apply
             the D068 cutoff rule.
  test       Separate, explicitly authorized step. Scores the sealed holdout and each external set once with the
             frozen winner as a 75-member ensemble mean and reports the call at the frozen cutoff.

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

import herg_data as hd  # noqa: E402
import pgp_head as ph  # noqa: E402
import sub_data as sd  # noqa: E402
import sub_head as sh  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

HergStop = sr.SubStop
CANDIDATES = ("A", "B", "C", "D")
EXPECTED_HOLDOUTS = 15            # a structure is held out once per repetition and seed: 5 x 3
SEALED_NAMES = ("holdout",) + hd.EXTERNALS

METRIC_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "arm", "n_train", "n_train_pos", "n_val", "n_val_pos",
    "auprc", "auroc", "n_val_excl_pool", "n_val_pos_excl_pool", "auprc_excl_pool",
) + tuple(f"{k}_{s}" for s in hd.SLICES for k in ("n_val", "n_val_pos", "auprc")) + ("detail",)
PRED_COLUMNS = ("cell_index", "arm", "ik", "label", "slice", "p")
BIAS_NOTE = (
    "All development-matrix numbers are selection-biased (best l2 of the grid for arm A and best of four "
    "arms). The sealed scores are the unbiased figures."
)
SD_NOTE = "SDs are descriptive across members; folds overlap, so they are not independent-sample intervals."
SLICE_NOTE = ("Assay-class slices are report-only (D068): they come from a keyword rule on ChEMBL_37 assay "
              "descriptions for the compounds that match, and never enter selection, cutoff or freeze.")

verify_hash = sr.verify_hash
arm_of = sr.arm_of


def load_config(path, expected_sha256: str) -> dict:
    sr.verify_hash("config", path, expected_sha256)
    cfg = td.read_json(path)
    for key in ("sources", "split", "members", "arms", "shared_head", "selection", "slices", "threshold",
                "report_only", "test"):
        if key not in cfg:
            raise HergStop(f"Config is missing '{key}'.")
    if tuple(cfg["selection"]["candidate_order"]) != CANDIDATES:
        raise HergStop("Config candidate_order must be A, B, C, D.")
    sh.validate_cfg(cfg["shared_head"])
    for name in ("B", "C"):
        ta.validate_spec({"kind": cfg["arms"][name]["kind"], "params": cfg["arms"][name]["params"]})
    if cfg["arms"]["A"].get("class_weight") != "balanced":
        raise HergStop("Arm A must carry class_weight 'balanced' (D056, D068).")
    if not cfg["arms"]["A"]["l2_grid"]:
        raise HergStop("Arm A needs an l2 grid.")
    if tuple(cfg["slices"]["names"]) != hd.SLICES:
        raise HergStop(f"Config slices must be {hd.SLICES}.")
    th = cfg["threshold"]
    if th.get("precision_floor") is not None or th.get("min_flagged") is not None:
        raise HergStop("The frozen config must not carry a precision floor or flagged count; they come from a "
                       "separate decision entry (D068 section 5).")
    for p in cfg["report_only"]["adjusted_precision_priors"]:
        if not 0 < float(p) < 1:
            raise HergStop("Adjusted-precision priors must lie in (0, 1).")
    return cfg


def arm_labels(cfg) -> list:
    """Every fitted (arm, hyperparameter) label: A@<l2> for each l2, then B, C, D."""
    return [f"A@{l2:g}" for l2 in cfg["arms"]["A"]["l2_grid"]] + ["B", "C", "D"]


def priors_of(cfg) -> tuple:
    return tuple(float(p) for p in cfg["report_only"]["adjusted_precision_priors"])


# ------------------------------------------------------------------------------ split mode
def render_split_markdown(report: dict) -> str:
    h = report["herg"]
    lines = ["# hERG split report (D068, Tripwire-hERG-001)", "",
             f"Training block: structures {report['n_structures']}, compounds {report['n_compounds']} (InChIKey "
             f"connectivity), groups {report['n_groups']}; holdout {report['n_holdout_compounds']} compounds, "
             f"development {report['n_dev_compounds']}.", "",
             f"- training rows: {h['source_rows']}; kept structures: {h['kept']['n']} ({h['kept']['positives']} positive)"]
    for reason, c in sorted(h["drops"].items()):
        lines.append(f"  - {reason}: {c['n']} rows ({c['positives']} positive)")
    for part in ("dev", "holdout"):
        c = h["by_part"].get(part, {"n": 0, "positives": 0})
        lines.append(f"- {part}: {c['n']} labeled ({c['positives']} positive)")
    f = h["fold_support"]
    lines += [f"- development validation folds (25): n {f['n_min']} to {f['n_max']}; positives "
              f"{f['pos_min']} to {f['pos_max']} (median {f['pos_median']})", "", "External test sets (sealed, not split):"]
    for name, e in report["externals"].items():
        lines.append(f"- {name}: {e['kept']['n']} structures ({e['kept']['positives']} positive) from {e['source_rows']} "
                     f"rows; {e['in_train_block_structures']} share a connectivity block with the training block; "
                     f"{e['shared_full_inchikey_with_train']} share a full InChIKey with it; "
                     f"{e['in_pool_structures']} in the inhibition pool")
    lines += ["", "Slices (report-only), development / holdout structures (positives):"]
    for s in hd.SLICES:
        d, t = report["slices"]["dev"][s], report["slices"]["holdout"][s]
        lines.append(f"- {s}: development {d['n']} ({d['positives']}), holdout {t['n']} ({t['positives']})")
    lines += ["", "Inhibition-pool overlap (compounds, by connectivity block): "
              f"development {report['pool_overlap']['dev']}, holdout {report['pool_overlap']['holdout']}.", "",
              "No label-based stratification or balancing was used.", ""]
    return "\n".join(lines)


def _slice_support_over_folds(dev_structs, folds, k) -> dict:
    out = {}
    for s in hd.SLICES:
        rows = hd.fold_support([st for st in dev_structs if st["slice"] == s], folds, k)
        out[s] = {"n_min": min(r["validation"] for r in rows), "pos_min": min(r["validation_pos"] for r in rows),
                  "n_median": float(np.median([r["validation"] for r in rows]))}
    return out


def run_split(args) -> dict:
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    hashes = {"config": args.config_sha256}
    src = cfg["sources"]["herg"]
    hdir = Path(args.herg_dir)
    hashes["source_herg"] = verify_hash("source herg", hdir / src["file"], src["sha256"])
    hashes["partition_table"] = verify_hash("partition table", hdir / src["partition_file"], src["partition_sha256"])
    hashes["pool"] = verify_hash("pool", args.pool_csv, cfg["pool_overlap_reference"]["sha256"])
    hashes["slice_table"] = verify_hash("slice table", args.slice_table, args.slice_table_sha256)
    parts = hd.read_herg_rows(hdir / src["file"], hdir / src["partition_file"])
    sizes = {p: len(r) for p, r in parts.items()}
    if sizes != src["partition_sizes"]:
        raise HergStop(f"Partition sizes {sizes} differ from the config {src['partition_sizes']}.")
    slice_of = {row["ik"]: row["slice"] for row in td.read_csv_rows(args.slice_table)}
    if not set(slice_of.values()) <= set(hd.SLICES):
        raise HergStop("The slice table carries an unknown slice.")
    pool_ik14 = set()
    for row in td.read_csv_rows(args.pool_csv):
        info = sd.structure_info(row["SMILES"])
        if info is not None:
            pool_ik14.add(info["ik14"])

    kept, drops = hd.build_table(parts[hd.TRAIN])
    structures, compounds = hd.build_structures(kept, pool_ik14, frozenset(), slice_of)
    sp = cfg["split"]
    test_ids = sd.assign_test(compounds, sp["test_fraction"], sp["large_group_min"], sp["test_seed"])
    dev_ids = set(compounds) - test_ids
    part_of = {cid: ("holdout" if cid in test_ids else "dev") for cid in compounds}
    folds = sd.assign_dev_folds(compounds, dev_ids, sp["dev_folds"], sp["dev_repetitions"], sp["dev_fold_seed_base"])
    dev_structs = [s for s in structures if s["compound_id"] in dev_ids]
    holdout_structs = [s for s in structures if s["compound_id"] in test_ids]
    support_rows = hd.fold_support(dev_structs, folds, sp["dev_folds"])
    bad = hd.check_fold_support(support_rows)
    if bad:
        raise HergStop(f"{len(bad)} development validation folds lack a class: {bad[:5]}")
    pos = sorted(r["validation_pos"] for r in support_rows)

    train_ik14, train_ik = set(compounds), {s["ik"] for s in structures}
    externals, ext_structs = {}, {}
    for name in hd.EXTERNALS:
        kept_e, drops_e = hd.build_table(parts[name])
        st_e, _ = hd.build_structures(kept_e, pool_ik14, train_ik14, slice_of)
        ext_structs[name] = st_e
        externals[name] = {
            "source_rows": len(parts[name]), "drops": drops_e,
            "kept": {"n": len(st_e), "positives": sum(s["labels"][hd.ENDPOINT] for s in st_e)},
            "in_train_block_structures": sum(s["in_train_block"] for s in st_e),
            "shared_full_inchikey_with_train": sum(1 for s in st_e if s["ik"] in train_ik),
            "in_pool_structures": sum(s["in_pool"] for s in st_e),
            "slices": hd.slice_support(st_e),
        }
    report = {
        "decision": "D068", "mode": "split", "input_sha256": hashes,
        "n_structures": len(structures), "n_compounds": len(compounds),
        "n_groups": len({c["group"] for c in compounds.values()}),
        "n_holdout_compounds": len(test_ids), "n_dev_compounds": len(dev_ids),
        "holdout_fraction_of_compounds": len(test_ids) / len(compounds),
        "pool_overlap": {"dev": sum(compounds[c]["in_pool"] for c in dev_ids),
                         "holdout": sum(compounds[c]["in_pool"] for c in test_ids)},
        "no_label_balancing": True,
        "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "herg_data.py"),
        "sub_data_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_data.py"),
        "hostname": socket.gethostname(),
        "herg": {
            "source_rows": len(parts[hd.TRAIN]), "drops": drops,
            "kept": {"n": len(kept), "positives": sum(r["label"] for r in kept)},
            "by_part": hd.part_support(structures, part_of),
            "fold_support": {"n_min": min(r["validation"] for r in support_rows),
                             "n_max": max(r["validation"] for r in support_rows),
                             "pos_min": pos[0], "pos_max": pos[-1], "pos_median": float(np.median(pos))},
        },
        "externals": externals,
        "slices": {"dev": hd.slice_support(dev_structs), "holdout": hd.slice_support(holdout_structs),
                   "dev_validation_folds": _slice_support_over_folds(dev_structs, folds, sp["dev_folds"]),
                   "note": SLICE_NOTE},
    }
    td.write_csv_exclusive(out_dir / "structures_dev.csv", hd.STRUCTURE_COLUMNS, [hd.structure_record(s) for s in dev_structs])
    td.write_csv_exclusive(out_dir / "structures_holdout.csv", hd.STRUCTURE_COLUMNS, [hd.structure_record(s) for s in holdout_structs])
    outputs = ["structures_dev.csv", "structures_holdout.csv"]
    for name in hd.EXTERNALS:
        fname = f"structures_{name}.csv"
        td.write_csv_exclusive(out_dir / fname, hd.STRUCTURE_COLUMNS, [hd.structure_record(s) for s in ext_structs[name]])
        outputs.append(fname)
    td.write_csv_exclusive(
        out_dir / "dev_fold_assignments.csv", hd.FOLD_COLUMNS,
        [{"repetition": rep, "compound_id": cid, "fold": fold}
         for rep, assignment in sorted(folds.items()) for cid, fold in sorted(assignment.items())])
    td.write_csv_exclusive(
        out_dir / "compounds.csv", hd.COMPOUND_COLUMNS,
        [{"compound_id": cid, "group": c["group"], "part": part_of[cid],
          "n_structures": len(c["structures"]), "in_pool": c["in_pool"]} for cid, c in sorted(compounds.items())])
    td.write_csv_exclusive(out_dir / "dev_fold_support.csv", ("repetition", "fold", "validation", "validation_pos"), support_rows)
    outputs += ["dev_fold_assignments.csv", "compounds.csv"]
    td.write_json_exclusive(out_dir / "split_report.json", report)
    with open(out_dir / "split_report.md", "x") as handle:
        handle.write(render_split_markdown(report))
    report["output_sha256"] = {n: td.sha256_file(out_dir / n) for n in outputs}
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
    y = np.array([s["labels"][hd.ENDPOINT] for s in train], dtype=int)
    if len(np.unique(y)) < 2:
        raise HergStop("Training fold lacks a class.")
    out = {}

    def features(kind, structs):
        smiles = [s["SMILES"] for s in structs]
        lookup = fp_lookup if kind == "morgan" else emb_lookup
        return lookup(smiles) if smiles else np.empty((0, 0))

    for lab in [l for l in labels if arm_of(l) in ("A", "B", "C") and l in wanted]:
        arm = arm_of(lab)
        if arm == "A":
            spec = {"kind": "logistic", "l2": float(lab.split("@")[1]), "class_weight": cfg["arms"]["A"]["class_weight"]}
            kind = "embedding"
        else:
            spec = {"kind": cfg["arms"][arm]["kind"], "params": cfg["arms"][arm]["params"]}
            kind = ta.feature_kind(spec)
        head = ta.fit_head(spec, features(kind, train), y, seed=seed, n_jobs=n_jobs,
                           logistic_defaults={"max_iter": cfg["arms"]["A"]["max_iter"], "tol": cfg["arms"]["A"]["tol"]})
        out[lab] = {"info": {"n_train": len(train), "n_train_pos": int(y.sum()),
                             "detail": f"converged={head['converged']};iterations={head['iterations']}"},
                    "pred": {name: head["predict"](features(kind, structs)) if structs else np.empty(0)
                             for name, structs in eval_sets.items()}}
    if "D" in wanted:
        head_cfg = cfg["shared_head"]
        inner = sd.inner_split(compounds, {s["compound_id"] for s in train}, head_cfg["inner_validation_fraction"], seed)
        fit_s = [s for s in train if s["compound_id"] not in inner]
        in_s = [s for s in train if s["compound_id"] in inner]
        if not fit_s or not in_s:
            raise HergStop("Head: empty fit or inner-validation set.")

        def y_of(structs):
            return np.array([s["labels"][hd.ENDPOINT] for s in structs], dtype=float)

        fitted = ph.fit_pgp_head(features("embedding", fit_s), y_of(fit_s), features("embedding", in_s),
                                 y_of(in_s), head_cfg, seed, torch_threads)
        out["D"] = {"info": {"n_train": len(train), "n_train_pos": int(y.sum()),
                             "detail": f"best_epoch={fitted['best_epoch']};epochs_run={fitted['epochs_run']}"},
                    "pred": {name: fitted["predict"](features("embedding", structs)) if structs else np.empty(0)
                             for name, structs in eval_sets.items()}}
    return out


def metric_row(member, lab, info, val, p) -> dict:
    y = np.array([s["labels"][hd.ENDPOINT] for s in val], dtype=int)
    m = td.binary_metrics(y, p)
    keep = np.array([s["in_pool"] == 0 for s in val], dtype=bool)
    mx = td.binary_metrics(y[keep], p[keep]) if keep.any() else td.binary_metrics([], [])
    row = {
        "cell_index": member["cell_index"], "repetition": member["repetition"], "fold": member["fold"],
        "seed": member["seed"], "arm": lab, "n_train": info["n_train"], "n_train_pos": info["n_train_pos"],
        "n_val": m["n"], "n_val_pos": m["n_pos"], "auprc": m["auprc"], "auroc": m["auroc"],
        "n_val_excl_pool": mx["n"], "n_val_pos_excl_pool": mx["n_pos"], "auprc_excl_pool": mx["auprc"],
        "detail": info["detail"],
    }
    labels = np.array([s["slice"] for s in val])
    for s in hd.SLICES:
        sel = labels == s
        ms = td.binary_metrics(y[sel], p[sel]) if sel.any() else td.binary_metrics([], [])
        row[f"n_val_{s}"], row[f"n_val_pos_{s}"], row[f"auprc_{s}"] = ms["n"], ms["n_pos"], ms["auprc"]
    return row


# --------------------------------------------------------------------- race summary (pure)
def summarize(rows, cfg) -> dict:
    """Per candidate: mean AUPRC over members, with prevalence beside it and AUPRC minus prevalence.
    Arm A reports its best l2 (exact tie to the larger l2). Stops on an undefined AUPRC or a wrong count.
    Slice AUPRCs are report-only: undefined members are counted, never an error, never used for selection."""
    n_members = cfg["members"]["n_members"]
    entry, l2_means = {}, {}

    def block(sel, lab):
        stats = td.mean_sd([r["auprc"] for r in sel])
        if stats["n_undefined"] > 0:
            raise HergStop(f"{lab}: undefined AUPRC in {stats['n_undefined']} members.")
        prevalence = float(np.mean([r["n_val_pos"] / r["n_val"] for r in sel]))
        slices = {}
        for s in hd.SLICES:
            with_n = [r for r in sel if r[f"n_val_{s}"] > 0]
            slices[s] = {"auprc": td.mean_sd([r[f"auprc_{s}"] for r in sel]),
                         "prevalence": float(np.mean([r[f"n_val_pos_{s}"] / r[f"n_val_{s}"] for r in with_n])) if with_n else None,
                         "mean_n_val": float(np.mean([r[f"n_val_{s}"] for r in sel]))}
        return {"label": lab, "auprc": stats, "auroc": td.mean_sd([r["auroc"] for r in sel]),
                "auprc_excl_pool": td.mean_sd([r["auprc_excl_pool"] for r in sel]),
                "prevalence": prevalence, "auprc_minus_prevalence": stats["mean"] - prevalence,
                "slices_report_only": slices}

    for lab in arm_labels(cfg):
        sel = [r for r in rows if r["arm"] == lab]
        if len(sel) != n_members:
            raise HergStop(f"{lab}: {len(sel)} members, expected {n_members}.")
        if arm_of(lab) == "A":
            l2_means[float(lab.split("@")[1])] = (lab, block(sel, lab))
        else:
            entry[lab] = block(sel, lab)
    best_l2 = max(l2_means, key=lambda v: (l2_means[v][1]["auprc"]["mean"], v))
    entry["A"] = dict(l2_means[best_l2][1], l2=best_l2,
                      all_l2_means={f"{k:g}": v[1]["auprc"]["mean"] for k, v in sorted(l2_means.items())},
                      at_grid_edge=best_l2 in (min(l2_means), max(l2_means)))
    return entry


def select_winner(summary, cfg) -> dict:
    order = list(cfg["selection"]["candidate_order"])
    best = max(order, key=lambda a: (summary[a]["auprc"]["mean"], -order.index(a)))
    return {"winner": best, "label": summary[best]["label"],
            "mean_auprc_selection_biased": summary[best]["auprc"]["mean"],
            "mean_prevalence": summary[best]["prevalence"],
            "all_candidate_means": {a: summary[a]["auprc"]["mean"] for a in order},
            "selection_biased": True, "slices_used_for_selection": False}


def fine_tune_trigger(summary) -> dict:
    """D056 section 4 carried over (D068 section 3): the frozen-encoder arms (A, C, D) all lose to the ECFP4
    baseline (B) on mean AUPRC. Reported only; a true value means report and stop."""
    b = summary["B"]["auprc"]["mean"]
    encoder_arms = {a: summary[a]["auprc"]["mean"] for a in ("A", "C", "D")}
    return {"arm_B_mean_auprc": b, "encoder_arm_means": encoder_arms,
            "triggered": bool(all(v < b for v in encoder_arms.values()))}


def paired_vs_a(rows, summary) -> dict:
    base_label = summary["A"]["label"]
    base = {r["cell_index"]: r["auprc"] for r in rows if r["arm"] == base_label}
    out = {}
    for arm in ("B", "C", "D"):
        diffs = [r["auprc"] - base[r["cell_index"]] for r in rows if r["arm"] == arm]
        stats = td.mean_sd(diffs)
        stats["members_better"] = sum(1 for d in diffs if d > 0)
        out[arm] = stats
    return out


# ------------------------------------------------------------------------------ run setup
def load_dev(args, cfg):
    sdir = Path(args.herg_split_dir)
    hashes = {
        "config": args.config_sha256,
        "structures_dev": verify_hash("structures_dev", sdir / "structures_dev.csv", args.structures_dev_sha256),
        "dev_fold_assignments": verify_hash("dev_fold_assignments", sdir / "dev_fold_assignments.csv", args.folds_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    dev = hd.read_structures(sdir / "structures_dev.csv")
    folds = sd.read_folds(sdir / "dev_fold_assignments.csv")
    reps = cfg["split"]["dev_repetitions"]
    if set(folds) != set(range(1, reps + 1)):
        raise HergStop("Fold assignments do not cover the configured repetitions.")
    for rep, assignment in folds.items():
        if {s["compound_id"] for s in dev} != set(assignment):
            raise HergStop(f"Repetition {rep}: fold assignments do not match the development compounds.")
    return dev, folds, hashes


def run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, extra=None, only=None):
    structures = list(dev) + (list(extra) if extra else [])
    ordered = sorted({s["SMILES"] for s in structures})
    emb = sr.embed_member(ops, builder, member, args, ordered, tp)
    train, val = sr.split_by_fold(dev, folds, member)
    eval_sets = {"sealed": list(extra)} if extra is not None else {"val": val}
    t3 = time.time()
    fitted = fit_member(cfg, member, train, eval_sets, sr.make_lookup(ordered, emb["matrix"]), fp_lookup,
                        args.lgbm_threads, args.torch_threads, only=only, compounds=compounds)
    emb["timing"]["head_seconds"] = time.time() - t3
    emb["timing"]["member_seconds"] = time.time() - emb["t0"]
    return {"member": member, "gate": emb["gate"], "timing": emb["timing"], "state_sha256": emb["state_sha256"],
            "embedding_dim": int(emb["matrix"].shape[1]), "n_embedded": len(ordered),
            "fitted": fitted, "val": val, "sealed": list(extra) if extra else None}


# -------------------------------------------------------------------------------- race mode
def run_race(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise HergStop("The hERG race on the frozen encoders is not authorized.")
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
            raise HergStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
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
            "mode": "race_timing_only", "decision": "D068", "cell_index": r["member"]["cell_index"],
            "timing": r["timing"], "per_member_seconds": r["timing"]["member_seconds"], "n_members": n,
            "extrapolated_total_seconds": r["timing"]["member_seconds"] * n,
            "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
            "requested_wall_seconds": args.requested_wall_seconds, "gate": r["gate"],
            "state_sha256": r["state_sha256"], "embedding_dim": r["embedding_dim"], "n_embedded": r["n_embedded"],
            "lgbm_threads": args.lgbm_threads, "torch_threads": args.torch_threads,
            "lightgbm_version": lightgbm.__version__, "accelerator": args.accelerator,
            "hostname": socket.gethostname(), "batch_size": args.batch_size,
            "total_seconds_including_setup": time.time() - started, "input_sha256": hashes,
            "sealed_file_loaded": False,
        }
        if args.requested_wall_seconds is not None:
            record["extrapolated_fraction_of_requested_wall"] = record["extrapolated_total_seconds"] / args.requested_wall_seconds
            record["fits_requested_wall"] = bool(record["extrapolated_total_seconds"] < args.requested_wall_seconds)
        td.write_json_exclusive(out_dir / f"herg_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    rows, preds = [], []
    for r in results:
        for lab, f in sorted(r["fitted"].items()):
            rows.append(metric_row(r["member"], lab, f["info"], r["val"], f["pred"]["val"]))
            for s, p in zip(r["val"], f["pred"]["val"]):
                preds.append({"cell_index": r["member"]["cell_index"], "arm": lab, "ik": s["ik"],
                              "label": s["labels"][hd.ENDPOINT], "slice": s["slice"], "p": f"{p:.8f}"})
    summary = summarize(rows, cfg)
    selection = select_winner(summary, cfg)
    td.write_csv_exclusive(out_dir / "herg_race_member_metrics.csv", METRIC_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "herg_race_val_predictions.csv", PRED_COLUMNS, preds)
    manifest = {
        "decision": "D068", "mode": "race", "n_members": len(results), "input_sha256": hashes,
        "sealed_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "herg_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "pgp_head.py"),
        "sub_head_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_head.py"),
        "sub_run_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_run.py"),
        "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "torch_threads": args.torch_threads, "accelerator": args.accelerator,
        "hostname": socket.gethostname(), "batch_size": args.batch_size,
        "reference_tolerance": args.reference_tolerance, "summary": summary, "selection": selection,
        "fine_tune_trigger": fine_tune_trigger(summary), "paired_vs_arm_a": paired_vs_a(rows, summary),
        "bias_note": BIAS_NOTE, "sd_note": SD_NOTE, "slice_note": SLICE_NOTE,
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
                     "seconds": r["timing"]["member_seconds"]} for r in results],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "outputs": ["herg_race_member_metrics.csv", "herg_race_val_predictions.csv"],
    }
    td.write_json_exclusive(out_dir / "herg_race_summary.json", manifest)
    return manifest


# ---------------------------------------------------------------------------- threshold mode
def _slice_calls(scores, labels, slices, cutoff, priors) -> dict:
    out = {}
    sl = np.asarray(slices)
    for s in hd.SLICES:
        sel = sl == s
        y = np.asarray(labels)[sel]
        out[s] = (hd.call_at(np.asarray(scores)[sel], y, cutoff, priors) if sel.any() else None)
    return out


def run_threshold(args) -> dict:
    """No model and no sealed file: the cutoff table, and the D068 rule only when a floor, a count and a
    decision reference are all given."""
    cfg = load_config(args.config, args.config_sha256)
    if args.arm_label not in arm_labels(cfg):
        raise HergStop(f"--arm-label {args.arm_label!r} is not one of {arm_labels(cfg)}.")
    given = [args.precision_floor is not None, args.min_flagged is not None, args.decision_ref is not None]
    if any(given) and not all(given):
        raise HergStop("--precision-floor, --min-flagged and --decision-ref must be given together or not at all.")
    out_dir = tr.new_output_dir(args.out_dir)
    pred_sha = verify_hash("val_predictions", args.val_predictions, args.val_predictions_sha256)
    rows = td.read_csv_rows(args.val_predictions)
    oof = hd.oof_scores(rows, args.arm_label, EXPECTED_HOLDOUTS)
    iks = sorted(oof)
    scores = [oof[i][0] for i in iks]
    labels = [oof[i][1] for i in iks]
    slices = [oof[i][2] for i in iks]
    priors = priors_of(cfg)
    table = hd.threshold_table(scores, labels, priors)
    cols = tuple(table[0].keys())
    td.write_csv_exclusive(out_dir / "herg_threshold_table.csv", cols, table)
    report = {"decision": "D068", "mode": "threshold", "arm_label": args.arm_label,
              "input_sha256": {"config": args.config_sha256, "val_predictions": pred_sha},
              "script_sha256": td.sha256_file(__file__), "data_script_sha256": td.sha256_file(SCRIPT_DIR / "herg_data.py"),
              "holdouts_per_structure": EXPECTED_HOLDOUTS, "score": "mean over the members that held the structure out",
              "n": len(labels), "n_pos": int(sum(labels)), "prevalence": float(np.mean(labels)),
              "adjusted_precision_priors": list(priors), "table": "herg_threshold_table.csv",
              "sealed_file_loaded": False, "result": None,
              "note": ("Development out-of-fold scores average 15 members; the sealed scoring uses a 75-member mean, "
                       "which is smoother, so sealed precision and recall at a cutoff are measured, not assumed. "
                       + SLICE_NOTE)}
    if all(given):
        result = hd.choose_cutoff(scores, labels, args.precision_floor, args.min_flagged, priors)
        report["decision_ref"] = args.decision_ref
        report["result"] = result
        if result["status"] == "ok":
            report["slice_calls_at_cutoff_report_only"] = _slice_calls(scores, labels, slices, result["cutoff"], priors)
    td.write_json_exclusive(out_dir / "herg_threshold_report.json", report)
    return report


# -------------------------------------------------------------------------------- test mode
def load_winners(path, expected_sha256: str, cfg) -> dict:
    """The frozen winners config: winning arm label, arm-to-model mapping, cutoff and race provenance."""
    verify_hash("winners_config", path, expected_sha256)
    raw = td.read_json(path)
    for key in ("race", "winner", "arm_to_model", "threshold"):
        if key not in raw:
            raise HergStop(f"The winners config is missing '{key}'.")
    if raw["winner"] not in set(arm_labels(cfg)):
        raise HergStop(f"Winner {raw['winner']!r} is not one of {arm_labels(cfg)}.")
    if set(raw["arm_to_model"]) != set(CANDIDATES) or not all(str(v).strip() for v in raw["arm_to_model"].values()):
        raise HergStop("arm_to_model must name a model for each of A, B, C, D.")
    th = raw["threshold"]
    if not isinstance(th.get("value"), (int, float)) or th.get("status") != "ok":
        raise HergStop("The winners config needs a frozen cutoff with status 'ok'.")
    if not str(th.get("decision_ref", "")).strip():
        raise HergStop("The frozen cutoff needs the decision reference that set the precision floor and flagged count.")
    return raw


def partition_report(structs, mean_p, cutoff, priors) -> dict:
    y = np.array([s["labels"][hd.ENDPOINT] for s in structs], dtype=int)
    pool_ok = np.array([s["in_pool"] == 0 for s in structs], dtype=bool)
    train_ok = np.array([s["in_train_block"] == 0 for s in structs], dtype=bool)
    both = 0 < y.sum() < len(y)
    out = {"ensemble": td.binary_metrics(y, mean_p),
           "at_frozen_cutoff": hd.call_at(mean_p, y, cutoff, priors) if both else None}
    out["excl_pool_overlap"] = (td.binary_metrics(y[pool_ok], mean_p[pool_ok]) if pool_ok.any() else None)
    if (~train_ok).any():     # external sets: with and without connectivity blocks shared with the training block
        out["excl_train_block_overlap"] = td.binary_metrics(y[train_ok], mean_p[train_ok]) if train_ok.any() else None
        out["n_shared_with_train_block"] = int((~train_ok).sum())
    labels = np.array([s["slice"] for s in structs])
    out["slices_report_only"] = {s: (td.binary_metrics(y[labels == s], mean_p[labels == s]) if (labels == s).any() else None)
                                 for s in hd.SLICES}
    return out


def run_test(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise HergStop("Scoring on the frozen encoders is not authorized.")
    if args.authorize_sealed_scoring is not True:
        raise HergStop("Scoring the sealed partitions needs --authorize-sealed-scoring.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    winners = load_winners(args.winners_config, args.winners_config_sha256, cfg)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    hashes["winners_config"] = args.winners_config_sha256
    sealed = {}
    paths = {"holdout": (args.structures_holdout, args.structures_holdout_sha256),
             "external_test_I": (args.structures_external_test_i, args.structures_external_test_i_sha256),
             "external_test_II": (args.structures_external_test_ii, args.structures_external_test_ii_sha256),
             "external_test_III": (args.structures_external_test_iii, args.structures_external_test_iii_sha256)}
    for name in SEALED_NAMES:
        path, sha = paths[name]
        hashes[f"structures_{name}"] = verify_hash(f"structures_{name}", path, sha)
        sealed[name] = hd.read_structures(path)
    all_sealed = [dict(s, partition=name) for name in SEALED_NAMES for s in sealed[name]]
    compounds = sr.compounds_from(dev)
    members = sr.select_members(args, cfg, tp)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    winner = winners["winner"]
    stack, results = [], []
    for member in members:
        r = run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, extra=all_sealed, only=winner)
        results.append(r)
        stack.append(r["fitted"][winner]["pred"]["sealed"])
    stack = np.stack(stack, axis=0)
    mean_p = stack.mean(axis=0)
    cutoff = float(winners["threshold"]["value"])
    priors = priors_of(cfg)
    summary, offset = {"winner": winner, "model": winners["arm_to_model"][arm_of(winner)],
                       "cutoff": cutoff, "decision_ref": winners["threshold"]["decision_ref"], "partitions": {}}, 0
    for name in SEALED_NAMES:
        n = len(sealed[name])
        part_p = mean_p[offset:offset + n]
        summary["partitions"][name] = partition_report(sealed[name], part_p, cutoff, priors)
        summary["partitions"][name]["member_auprc"] = td.mean_sd(
            [td.binary_metrics(np.array([s["labels"][hd.ENDPOINT] for s in sealed[name]], dtype=int),
                               stack[i, offset:offset + n])["auprc"] for i in range(stack.shape[0])])
        offset += n
    td.write_csv_exclusive(out_dir / "herg_sealed_ensemble.csv", ("partition", "ik", "label", "slice", "in_pool", "in_train_block", "p_mean"),
                           [{"partition": s["partition"], "ik": s["ik"], "label": s["labels"][hd.ENDPOINT], "slice": s["slice"],
                             "in_pool": s["in_pool"], "in_train_block": s["in_train_block"], "p_mean": f"{p:.8f}"}
                            for s, p in zip(all_sealed, mean_p)])
    with open(out_dir / "herg_sealed_member_probs.npy", "xb") as handle:
        np.save(handle, stack)
    manifest = {
        "decision": "D068", "mode": "test", "n_members": len(results), "input_sha256": hashes,
        "winner": winner, "script_sha256": td.sha256_file(__file__), "summary": summary,
        "hostname": socket.gethostname(),
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"]} for r in results],
        "note": ("each sealed partition scored once with the winner and cutoff frozen from development data alone; "
                 "75-member ensemble mean; external sets reported separately and never pooled; sets I and II are tiny "
                 "and descriptive only; " + SLICE_NOTE),
        "outputs": ["herg_sealed_ensemble.csv", "herg_sealed_member_probs.npy"],
    }
    td.write_json_exclusive(out_dir / "herg_sealed_summary.json", manifest)
    return manifest


# ---------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    split = sub.add_parser("split", help="hygiene and scaffold-grouped split of the training block; no model")
    for name in ("config", "config-sha256", "herg-dir", "slice-table", "slice-table-sha256", "pool-csv", "out-dir"):
        split.add_argument(f"--{name}", required=True)

    def model_args(p):
        for name in ("config", "config-sha256", "herg-split-dir", "structures-dev-sha256", "folds-sha256",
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

    race = sub.add_parser("race", help="four-arm race on the development matrix only")
    model_args(race)
    race.add_argument("--timing-only-cell", type=int, default=None)
    race.add_argument("--requested-wall-seconds", type=float, default=None)

    thr = sub.add_parser("threshold", help="cutoff table on the race validation predictions; no model, no sealed file")
    for name in ("config", "config-sha256", "val-predictions", "val-predictions-sha256", "arm-label", "out-dir"):
        thr.add_argument(f"--{name}", required=True)
    thr.add_argument("--precision-floor", type=float, default=None)
    thr.add_argument("--min-flagged", type=int, default=None)
    thr.add_argument("--decision-ref", default=None)

    test = sub.add_parser("test", help="sealed scoring with the frozen winner (separate authorized step)")
    model_args(test)
    for name in ("winners-config", "winners-config-sha256", "structures-holdout", "structures-holdout-sha256",
                 "structures-external-test-i", "structures-external-test-i-sha256",
                 "structures-external-test-ii", "structures-external-test-ii-sha256",
                 "structures-external-test-iii", "structures-external-test-iii-sha256"):
        test.add_argument(f"--{name}", required=True)
    test.add_argument("--authorize-sealed-scoring", action="store_true")
    args = parser.parse_args(argv)

    if args.mode == "split":
        report = run_split(args)
        print(json.dumps({"herg": report["herg"], "output_sha256": report["output_sha256"]}, default=str))
        return 0
    if args.mode == "race":
        result = run_race(args)
        print(json.dumps({"selection": result.get("selection"), "fine_tune_trigger": result.get("fine_tune_trigger")}
                         if "selection" in result else result, default=str))
        return 0
    if args.mode == "threshold":
        report = run_threshold(args)
        print(json.dumps(report["result"], default=str))
        return 0 if report["result"] is None or report["result"]["status"] == "ok" else 2
    result = run_test(args)
    print(json.dumps(result["summary"], default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
