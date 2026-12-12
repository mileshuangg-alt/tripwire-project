"""CYP substrate classifier: split, development-matrix race and sealed test scoring (D052-D055).

Subcommands
  split  No model. Reads the four pinned source files, builds the union table, applies the shared
         scaffold-grouped split (sealed test holdout plus a 5 x 5 development matrix) and writes the
         dev and test structure tables, fold assignments and a report. Stops if any development
         validation fold lacks a class for any isoform.
  race   Development matrix only. For each of the 75 members it takes the frozen updated-T121
         encoder of the matching cell (reference-prediction gate, state hash before and after),
         embeds the development structures, and fits arms A (L2 logistic grid), B (LightGBM on
         Morgan), C (LightGBM on the embedding) and D (shared four-output head). Per isoform the
         winner is the arm with the highest mean validation AUPRC; an exact tie goes to the earlier
         arm. The race never takes a test path and never loads the test table.
  test   Separate, explicitly authorized step. Scores the sealed test table once with the frozen
         per-isoform winners as a 75-member ensemble mean.

No defaults for paths, tolerances or accelerators. Every output goes into a new, empty directory.
The scientific constants live in the frozen config, whose SHA-256 is required on the command line.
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

import sub_data as sd  # noqa: E402
import sub_head as sh  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

ISOFORMS = sd.ISOFORMS
CANDIDATES = ("A", "B", "C", "D")

METRIC_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "isoform", "arm",
    "n_train", "n_train_pos", "n_val", "n_val_pos", "auprc", "auroc",
    "n_val_excl_pool", "n_val_pos_excl_pool", "auprc_excl_pool", "detail",
)
PRED_COLUMNS = ("cell_index", "isoform", "arm", "ik", "label", "p")
BIAS_NOTE = (
    "All development-matrix numbers are selection-biased (best l2 of the grid for arm A and best "
    "of four arms per isoform). The sealed test score is the unbiased figure."
)
SD_NOTE = "SDs are descriptive across members; folds overlap, so they are not independent-sample intervals."


class SubStop(RuntimeError):
    """A condition that stops the run; nothing is aggregated or substituted."""


def verify_hash(role: str, path, expected: str) -> str:
    actual = td.sha256_file(path)
    if actual != expected:
        raise SubStop(f"{role} hash mismatch: {actual} != {expected}")
    return actual


def load_config(path, expected_sha256: str) -> dict:
    verify_hash("config", path, expected_sha256)
    cfg = td.read_json(path)
    for key in ("isoforms", "sources", "split", "members", "arms", "shared_head", "selection"):
        if key not in cfg:
            raise SubStop(f"Config is missing '{key}'.")
    if tuple(cfg["isoforms"]) != ISOFORMS:
        raise SubStop(f"Config isoforms {cfg['isoforms']} differ from {ISOFORMS}.")
    if tuple(cfg["selection"]["candidate_order"]) != CANDIDATES:
        raise SubStop("Config candidate_order must be A, B, C, D.")
    sh.validate_cfg(cfg["shared_head"])
    for name in ("B", "C"):
        ta.validate_spec({"kind": cfg["arms"][name]["kind"], "params": cfg["arms"][name]["params"]})
    if not cfg["arms"]["A"]["l2_grid"]:
        raise SubStop("Arm A needs an l2 grid.")
    return cfg


def arm_labels(cfg) -> list:
    """Every fitted (arm, hyperparameter) label: A@<l2> for each l2, then B, C, D."""
    return [f"A@{l2:g}" for l2 in cfg["arms"]["A"]["l2_grid"]] + ["B", "C", "D"]


def arm_of(label: str) -> str:
    return label.split("@")[0]


# ------------------------------------------------------------------------------ split mode
def render_split_markdown(report: dict) -> str:
    lines = ["# CYP substrate split report (D055, Tripwire-CYP-014)", "",
             f"Union: {report['n_structures']} structures, {report['n_compounds']} compounds "
             f"(InChIKey connectivity), {report['n_groups']} groups; test {report['n_test_compounds']} "
             f"compounds, development {report['n_dev_compounds']}.", ""]
    for iso in ISOFORMS:
        s = report["isoforms"][iso]
        lines += [f"## {iso}", f"- source rows: {s['source_rows']}; kept structures: {s['kept']['n']} "
                  f"({s['kept']['positives']} positive)"]
        for reason, c in sorted(s["drops"].items()):
            lines.append(f"  - {reason}: {c['n']} rows ({c['positives']} positive)")
        for part in ("dev", "test"):
            c = s["by_part"].get(part, {"n": 0, "positives": 0})
            lines.append(f"- {part}: {c['n']} labeled ({c['positives']} positive)")
        f = s["fold_support"]
        lines += [f"- development validation folds (25): n {f['n_min']} to {f['n_max']}; positives "
                  f"{f['pos_min']} to {f['pos_max']} (median {f['pos_median']})", ""]
    lines += ["Inhibition-pool overlap (compounds, by connectivity block): "
              f"development {report['pool_overlap']['dev']}, test {report['pool_overlap']['test']}.", "",
              "No label-based stratification or balancing was used.", ""]
    return "\n".join(lines)


def run_split(args) -> dict:
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    hashes = {"config": args.config_sha256}
    tables, drops, source_rows = {}, {}, {}
    for iso in ISOFORMS:
        src = cfg["sources"][iso]
        if src["kind"] == "tdc":
            path = Path(args.tdc_dir) / src["file"]
            hashes[f"source_{iso}"] = verify_hash(f"source {iso}", path, src["sha256"])
            rows = sd.read_tdc_rows(path)
        else:
            paths = []
            for item in src["files"]:
                path = Path(args.ni_dir) / item["file"]
                hashes[f"source_{iso}_{item['file']}"] = verify_hash(f"source {iso}", path, item["sha256"])
                paths.append(path)
            rows = sd.read_ni_rows(paths)
        source_rows[iso] = len(rows)
        tables[iso], drops[iso] = sd.build_isoform_table(rows)
    pool_cfg = cfg["pool_overlap_reference"]
    hashes["pool"] = verify_hash("pool", args.pool_csv, pool_cfg["sha256"])
    pool_ik14 = set()
    for row in td.read_csv_rows(args.pool_csv):
        info = sd.structure_info(row["SMILES"])
        if info is not None:
            pool_ik14.add(info["ik14"])
    structures, compounds = sd.build_union(tables, pool_ik14)
    sp = cfg["split"]
    test_ids = sd.assign_test(compounds, sp["test_fraction"], sp["large_group_min"], sp["test_seed"])
    dev_ids = set(compounds) - test_ids
    part_of = {cid: ("test" if cid in test_ids else "dev") for cid in compounds}
    folds = sd.assign_dev_folds(compounds, dev_ids, sp["dev_folds"], sp["dev_repetitions"], sp["dev_fold_seed_base"])
    dev_structs = [s for s in structures if s["compound_id"] in dev_ids]
    test_structs = [s for s in structures if s["compound_id"] in test_ids]
    support_rows = sd.fold_support(dev_structs, folds, sp["dev_folds"])
    bad = sd.check_fold_support(support_rows)
    if bad:
        raise SubStop(f"{len(bad)} development validation folds lack a class for an isoform: {bad[:5]}")
    support = sd.isoform_support(structures, part_of)
    report = {
        "decision": "D055", "mode": "split", "input_sha256": hashes,
        "n_structures": len(structures), "n_compounds": len(compounds),
        "n_groups": len({c["group"] for c in compounds.values()}),
        "n_test_compounds": len(test_ids), "n_dev_compounds": len(dev_ids),
        "isoforms": {}, "pool_overlap": {
            "dev": sum(compounds[c]["in_pool"] for c in dev_ids),
            "test": sum(compounds[c]["in_pool"] for c in test_ids)},
        "no_label_balancing": True,
        "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_data.py"),
        "hostname": socket.gethostname(),
    }
    for iso in ISOFORMS:
        rows = [r for r in support_rows if r["isoform"] == iso]
        pos = sorted(r["validation_pos"] for r in rows)
        report["isoforms"][iso] = {
            "source_rows": source_rows[iso], "drops": drops[iso],
            "kept": {"n": len(tables[iso]), "positives": sum(r["label"] for r in tables[iso])},
            "by_part": support[iso],
            "fold_support": {"n_min": min(r["validation"] for r in rows), "n_max": max(r["validation"] for r in rows),
                             "pos_min": pos[0], "pos_max": pos[-1], "pos_median": float(np.median(pos))},
        }
    td.write_csv_exclusive(out_dir / "structures_dev.csv", sd.STRUCTURE_COLUMNS,
                           [sd.structure_record(s) for s in dev_structs])
    td.write_csv_exclusive(out_dir / "structures_test.csv", sd.STRUCTURE_COLUMNS,
                           [sd.structure_record(s) for s in test_structs])
    td.write_csv_exclusive(
        out_dir / "dev_fold_assignments.csv", sd.FOLD_COLUMNS,
        [{"repetition": rep, "compound_id": cid, "fold": fold}
         for rep, assignment in sorted(folds.items()) for cid, fold in sorted(assignment.items())])
    td.write_csv_exclusive(
        out_dir / "compounds.csv", sd.COMPOUND_COLUMNS,
        [{"compound_id": cid, "group": c["group"], "part": part_of[cid],
          "n_structures": len(c["structures"]), "in_pool": c["in_pool"]} for cid, c in sorted(compounds.items())])
    td.write_csv_exclusive(out_dir / "dev_fold_support.csv",
                           ("repetition", "fold", "isoform", "validation", "validation_pos"), support_rows)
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
def compounds_from(structures) -> dict:
    return {s["compound_id"]: {"group": s["group"]} for s in structures}


def select_members(args, cfg, tp) -> list:
    """The 75 substrate members: updated-T121 cells with repetition 1..5 and fold 1..5 (all seeds)."""
    cells = tp.vi.parse_cells(args.cells)
    if len(cells) != 150:
        raise SubStop(f"--cells must name the 150 updated-T121 cells; got {len(cells)}.")
    sp = cfg["split"]
    wanted = []
    for cell in cells:
        _trial, cell_dir = tp.cell_paths(args.run_root, args.trial_index, cell)
        plan = td.read_json(cell_dir / "cell_plan.json")
        if plan["repetition"] <= sp["dev_repetitions"] and plan["fold"] <= sp["dev_folds"]:
            wanted.append(cell)
    if len(wanted) != cfg["members"]["n_members"]:
        raise SubStop(f"Expected {cfg['members']['n_members']} members; the rule selected {len(wanted)}.")
    members = [tp.verify_cell(args.run_root, args.trial_index, c) for c in wanted]
    identities = {(m["repetition"], m["fold"], m["seed"]) for m in members}
    if len(identities) != len(members):
        raise SubStop("Duplicate member identity.")
    return members


def embed_member(ops, builder, member, args, ordered_smiles, tp) -> dict:
    """Build the member's frozen encoder, run the reference gate, embed, and re-check the state."""
    timing, t0 = {}, time.time()
    model, scaler, validation_df = builder(ops, member, args, args.split_manifest_root)
    timing["build_seconds"] = time.time() - t0
    state_before = tr.state_dict_sha256(model)
    t1 = time.time()
    names = validation_df["Molecule_Name"].tolist()
    native = tp.predict_native(model, scaler, validation_df["SMILES"].tolist(), args.batch_size)
    gate = tp.compare_to_reference(
        names, native, tp.load_reference(args.reference_dir, member["cell_index"]), args.reference_tolerance)
    gate["cell_index"] = member["cell_index"]
    timing["gate_seconds"] = time.time() - t1
    if not gate["within_tolerance"]:
        raise SubStop(f"Reference mismatch in cell {member['cell_index']}: {gate}")
    t2 = time.time()
    matrix = tr.encode(model, ordered_smiles, args.batch_size)
    timing["embed_seconds"] = time.time() - t2
    if tr.state_dict_sha256(model) != state_before:
        raise SubStop(f"Cell {member['cell_index']}: model state changed during embedding.")
    _trial, cell_dir = tp.cell_paths(args.run_root, args.trial_index, member["cell_index"])
    if td.sha256_file(cell_dir / "fit" / "best.ckpt") != member["checkpoint_sha256"]:
        raise SubStop(f"Cell {member['cell_index']}: checkpoint hash changed.")
    return {"matrix": matrix, "gate": gate, "timing": timing, "state_sha256": state_before,
            "t0": t0}


def split_by_fold(structures, folds, member):
    assignment = folds[member["repetition"]]
    train = [s for s in structures if assignment[s["compound_id"]] != member["fold"]]
    val = [s for s in structures if assignment[s["compound_id"]] == member["fold"]]
    return train, val


def _labels(structs, iso):
    return np.array([s["labels"][iso] for s in structs if iso in s["labels"]], dtype=int)


def fit_member(cfg, member, train, eval_sets, emb_lookup, fp_lookup, n_jobs, torch_threads,
               only=None, compounds=None) -> dict:
    """Fit the requested (arm label, isoform) pairs on one member's training fold.

    eval_sets: name -> list of structures. Returns {(label, iso): {"info": {...}, "pred": {name: array}}}
    where each array covers the structures of that set that carry a label for iso, in order.
    only: optional {iso: arm label}; default is every arm label for every isoform.
    """
    labels = arm_labels(cfg)
    wanted = {(lab, iso) for iso in ISOFORMS for lab in labels} if only is None else {(lab, iso) for iso, lab in only.items()}
    seed = member["seed"]
    out = {}
    feats = {}

    def features(kind, structs):
        smiles = [s["SMILES"] for s in structs]
        lookup = fp_lookup if kind == "morgan" else emb_lookup
        return lookup(smiles) if smiles else np.empty((0, 0))

    def per_iso(structs, iso):
        return [s for s in structs if iso in s["labels"]]

    for iso in ISOFORMS:
        tr_iso = per_iso(train, iso)
        y = _labels(tr_iso, iso)
        for lab in [l for l in labels if arm_of(l) in ("A", "B", "C") and (l, iso) in wanted]:
            arm = arm_of(lab)
            if len(np.unique(y)) < 2:
                raise SubStop(f"{iso}: training fold lacks a class.")
            if arm == "A":
                spec = {"kind": "logistic", "l2": float(lab.split("@")[1]), "class_weight": None}
                kind = "embedding"
            else:
                spec = {"kind": cfg["arms"][arm]["kind"], "params": cfg["arms"][arm]["params"]}
                kind = ta.feature_kind(spec)
            x = features(kind, tr_iso)
            head = ta.fit_head(spec, x, y, seed=seed, n_jobs=n_jobs,
                               logistic_defaults={"max_iter": cfg["arms"]["A"]["max_iter"], "tol": cfg["arms"]["A"]["tol"]})
            out[(lab, iso)] = {
                "info": {"n_train": len(tr_iso), "n_train_pos": int(y.sum()),
                         "detail": f"converged={head['converged']};iterations={head['iterations']}"},
                "pred": {name: head["predict"](features(kind, per_iso(structs, iso))) if per_iso(structs, iso)
                         else np.empty(0) for name, structs in eval_sets.items()},
            }
    if any(lab == "D" for lab, _ in wanted):
        head_cfg = cfg["shared_head"]
        inner = sd.inner_split(compounds, {s["compound_id"] for s in train}, head_cfg["inner_validation_fraction"], seed)
        fit_s = [s for s in train if s["compound_id"] not in inner]
        in_s = [s for s in train if s["compound_id"] in inner]
        if not fit_s or not in_s:
            raise SubStop("Shared head: empty fit or inner-validation set.")

        def label_matrix(structs):
            return np.array([[s["labels"].get(iso, np.nan) for iso in ISOFORMS] for s in structs], dtype=float)

        shared = sh.fit_shared_head(features("embedding", fit_s), label_matrix(fit_s),
                                    features("embedding", in_s), label_matrix(in_s), head_cfg, seed, torch_threads)
        probs = {name: shared["predict"](features("embedding", structs)) if structs else np.empty((0, 4))
                 for name, structs in eval_sets.items()}
        for j, iso in enumerate(ISOFORMS):
            if ("D", iso) not in wanted:
                continue
            tr_iso = per_iso(train, iso)
            out[("D", iso)] = {
                "info": {"n_train": len(tr_iso), "n_train_pos": int(_labels(tr_iso, iso).sum()),
                         "detail": f"best_epoch={shared['best_epoch']};epochs_run={shared['epochs_run']}"},
                "pred": {name: probs[name][[i for i, s in enumerate(structs) if iso in s["labels"]], j]
                         for name, structs in eval_sets.items()},
            }
    return out


def metric_row(member, iso, lab, info, val, p) -> dict:
    sub = [s for s in val if iso in s["labels"]]
    y = np.array([s["labels"][iso] for s in sub], dtype=int)
    m = td.binary_metrics(y, p)
    keep = np.array([s["in_pool"] == 0 for s in sub], dtype=bool)
    mx = td.binary_metrics(y[keep], p[keep]) if keep.any() else td.binary_metrics([], [])
    return {
        "cell_index": member["cell_index"], "repetition": member["repetition"], "fold": member["fold"],
        "seed": member["seed"], "isoform": iso, "arm": lab, "n_train": info["n_train"],
        "n_train_pos": info["n_train_pos"], "n_val": m["n"], "n_val_pos": m["n_pos"],
        "auprc": m["auprc"], "auroc": m["auroc"], "n_val_excl_pool": mx["n"],
        "n_val_pos_excl_pool": mx["n_pos"], "auprc_excl_pool": mx["auprc"], "detail": info["detail"],
    }


# --------------------------------------------------------------------- race summary (pure)
def summarize(rows, cfg) -> dict:
    """Per isoform and candidate: mean AUPRC over members. Arm A reports its best l2 (exact tie to
    the larger l2). Stops on any undefined AUPRC or a wrong member count."""
    n_members = cfg["members"]["n_members"]
    out = {}
    for iso in ISOFORMS:
        entry = {}
        l2_means = {}
        for lab in arm_labels(cfg):
            sel = [r for r in rows if r["isoform"] == iso and r["arm"] == lab]
            if len(sel) != n_members:
                raise SubStop(f"{iso} {lab}: {len(sel)} members, expected {n_members}.")
            stats = td.mean_sd([r["auprc"] for r in sel])
            if stats["n_undefined"] > 0:
                raise SubStop(f"{iso} {lab}: undefined AUPRC in {stats['n_undefined']} members.")
            if arm_of(lab) == "A":
                l2_means[float(lab.split("@")[1])] = (lab, stats)
            else:
                entry[lab] = {"label": lab, "auprc": stats,
                              "auroc": td.mean_sd([r["auroc"] for r in sel]),
                              "auprc_excl_pool": td.mean_sd([r["auprc_excl_pool"] for r in sel]),
                              "prevalence": float(np.mean([r["n_val_pos"] / r["n_val"] for r in sel]))}
        best_l2 = max(l2_means, key=lambda v: (l2_means[v][1]["mean"], v))
        lab, stats = l2_means[best_l2]
        sel = [r for r in rows if r["isoform"] == iso and r["arm"] == lab]
        entry["A"] = {"label": lab, "l2": best_l2, "auprc": stats,
                      "auroc": td.mean_sd([r["auroc"] for r in sel]),
                      "auprc_excl_pool": td.mean_sd([r["auprc_excl_pool"] for r in sel]),
                      "prevalence": float(np.mean([r["n_val_pos"] / r["n_val"] for r in sel])),
                      "all_l2_means": {f"{k:g}": v[1]["mean"] for k, v in sorted(l2_means.items())},
                      "at_grid_edge": best_l2 in (min(l2_means), max(l2_means))}
        out[iso] = entry
    return out


def select_winners(summary, cfg) -> dict:
    order = list(cfg["selection"]["candidate_order"])
    out = {}
    for iso, entry in summary.items():
        best = max(order, key=lambda a: (entry[a]["auprc"]["mean"], -order.index(a)))
        out[iso] = {
            "winner": best, "label": entry[best]["label"],
            "mean_auprc_selection_biased": entry[best]["auprc"]["mean"],
            "mean_prevalence": entry[best]["prevalence"],
            "all_candidate_means": {a: entry[a]["auprc"]["mean"] for a in order},
            "selection_biased": True,
        }
    return out


def paired_vs_a(rows, summary) -> dict:
    """Descriptive only: per-member AUPRC difference of each arm against arm A at its best l2."""
    out = {}
    for iso in ISOFORMS:
        base_label = summary[iso]["A"]["label"]
        base = {r["cell_index"]: r["auprc"] for r in rows if r["isoform"] == iso and r["arm"] == base_label}
        out[iso] = {}
        for arm in ("B", "C", "D"):
            diffs = [r["auprc"] - base[r["cell_index"]] for r in rows if r["isoform"] == iso and r["arm"] == arm]
            stats = td.mean_sd(diffs)
            stats["members_better"] = sum(1 for d in diffs if d > 0)
            out[iso][arm] = stats
    return out


# ------------------------------------------------------------------------------ run setup
def load_dev(args, cfg):
    hashes = {
        "config": args.config_sha256,
        "structures_dev": verify_hash("structures_dev", Path(args.substrate_dir) / "structures_dev.csv", args.structures_dev_sha256),
        "dev_fold_assignments": verify_hash("dev_fold_assignments", Path(args.substrate_dir) / "dev_fold_assignments.csv", args.folds_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    dev = sd.read_structures(Path(args.substrate_dir) / "structures_dev.csv")
    folds = sd.read_folds(Path(args.substrate_dir) / "dev_fold_assignments.csv")
    reps = cfg["split"]["dev_repetitions"]
    if set(folds) != set(range(1, reps + 1)):
        raise SubStop("Fold assignments do not cover the configured repetitions.")
    for rep, assignment in folds.items():
        if {s["compound_id"] for s in dev} != set(assignment):
            raise SubStop(f"Repetition {rep}: fold assignments do not match the development compounds.")
    return dev, folds, hashes


def make_lookup(ordered, matrix):
    index = {s: i for i, s in enumerate(ordered)}

    def lookup(smiles_list):
        return matrix[[index[s] for s in smiles_list]] if smiles_list else np.empty((0, matrix.shape[1]))

    return lookup


def run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, extra=None, only=None):
    structures = list(dev) + (list(extra) if extra else [])
    ordered = sorted({s["SMILES"] for s in structures})
    emb = embed_member(ops, builder, member, args, ordered, tp)
    train, val = split_by_fold(dev, folds, member)
    eval_sets = {"val": val}
    if extra is not None:
        eval_sets = {"test": list(extra)}
    t3 = time.time()
    fitted = fit_member(cfg, member, train, eval_sets, make_lookup(ordered, emb["matrix"]), fp_lookup,
                        args.lgbm_threads, args.torch_threads, only=only, compounds=compounds)
    emb["timing"]["head_seconds"] = time.time() - t3
    emb["timing"]["member_seconds"] = time.time() - emb["t0"]
    return {"member": member, "gate": emb["gate"], "timing": emb["timing"], "state_sha256": emb["state_sha256"],
            "embedding_dim": int(emb["matrix"].shape[1]), "n_embedded": len(ordered),
            "fitted": fitted, "val": val, "test": list(extra) if extra else None}


# -------------------------------------------------------------------------------- race mode
def run_race(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise SubStop("The substrate race on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    compounds = compounds_from(dev)
    members = select_members(args, cfg, tp)
    if args.timing_only_cell is not None:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise SubStop(f"--timing-only-cell {args.timing_only_cell} is not a substrate member cell.")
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
            "mode": "race_timing_only", "cell_index": r["member"]["cell_index"], "timing": r["timing"],
            "per_member_seconds": r["timing"]["member_seconds"], "n_members": n,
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
        td.write_json_exclusive(out_dir / f"substrate_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    rows, preds = [], []
    for r in results:
        for (lab, iso), f in sorted(r["fitted"].items()):
            rows.append(metric_row(r["member"], iso, lab, f["info"], r["val"], f["pred"]["val"]))
            sub = [s for s in r["val"] if iso in s["labels"]]
            for s, p in zip(sub, f["pred"]["val"]):
                preds.append({"cell_index": r["member"]["cell_index"], "isoform": iso, "arm": lab,
                              "ik": s["ik"], "label": s["labels"][iso], "p": f"{p:.8f}"})
    summary = summarize(rows, cfg)
    selection = select_winners(summary, cfg)
    td.write_csv_exclusive(out_dir / "substrate_race_member_metrics.csv", METRIC_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "substrate_race_val_predictions.csv", PRED_COLUMNS, preds)
    manifest = {
        "decision": "D055", "mode": "race", "n_members": len(results), "input_sha256": hashes,
        "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_head.py"),
        "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "torch_threads": args.torch_threads, "accelerator": args.accelerator,
        "hostname": socket.gethostname(), "batch_size": args.batch_size,
        "reference_tolerance": args.reference_tolerance, "summary": summary, "selection": selection,
        "paired_vs_arm_a": paired_vs_a(rows, summary), "bias_note": BIAS_NOTE, "sd_note": SD_NOTE,
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
                     "seconds": r["timing"]["member_seconds"]} for r in results],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "inhibition_output_untouched": True,
        "outputs": ["substrate_race_member_metrics.csv", "substrate_race_val_predictions.csv"],
    }
    td.write_json_exclusive(out_dir / "substrate_race_summary.json", manifest)
    return manifest


# -------------------------------------------------------------------------------- test mode
def load_winners(path, expected_sha256: str, cfg) -> dict:
    verify_hash("winners_config", path, expected_sha256)
    raw = td.read_json(path)
    if "race" not in raw or not isinstance(raw.get("winners"), dict) or set(raw["winners"]) != set(ISOFORMS):
        raise SubStop("Test scoring needs the frozen winners config: per-isoform 'winners' and a 'race' provenance block.")
    valid = set(arm_labels(cfg))
    for iso, lab in raw["winners"].items():
        if lab not in valid:
            raise SubStop(f"{iso}: winner {lab!r} is not one of {sorted(valid)}.")
    return raw


def run_test(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise SubStop("Scoring on the frozen encoders is not authorized.")
    if args.authorize_test_scoring is not True:
        raise SubStop("Scoring the sealed test partition needs --authorize-test-scoring.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    winners = load_winners(args.winners_config, args.winners_config_sha256, cfg)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    hashes["winners_config"] = args.winners_config_sha256
    hashes["structures_test"] = verify_hash("structures_test", args.structures_test, args.structures_test_sha256)
    test = sd.read_structures(args.structures_test)
    compounds = compounds_from(dev)
    members = select_members(args, cfg, tp)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    stacks = {iso: [] for iso in ISOFORMS}
    results = []
    for member in members:
        r = run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup,
                       extra=test, only=winners["winners"])
        results.append(r)
        for iso in ISOFORMS:
            stacks[iso].append(r["fitted"][(winners["winners"][iso], iso)]["pred"]["test"])
    out_rows, summary = [], {}
    for iso in ISOFORMS:
        sub = [s for s in test if iso in s["labels"]]
        stack = np.stack(stacks[iso], axis=0)
        mean_p = stack.mean(axis=0)
        y = np.array([s["labels"][iso] for s in sub], dtype=int)
        keep = np.array([s["in_pool"] == 0 for s in sub], dtype=bool)
        members_m = [td.binary_metrics(y, stack[i]) for i in range(stack.shape[0])]
        summary[iso] = {
            "winner": winners["winners"][iso], "ensemble": td.binary_metrics(y, mean_p),
            "ensemble_excl_pool_overlap": td.binary_metrics(y[keep], mean_p[keep]) if keep.any() else None,
            "member_auprc": td.mean_sd([m["auprc"] for m in members_m]),
            "member_auroc": td.mean_sd([m["auroc"] for m in members_m]),
        }
        for s, p in zip(sub, mean_p):
            out_rows.append({"isoform": iso, "ik": s["ik"], "label": s["labels"][iso],
                             "in_pool": s["in_pool"], "p_mean": f"{p:.8f}"})
        with open(out_dir / f"substrate_test_member_probs_{iso}.npy", "xb") as handle:
            np.save(handle, stack)
    td.write_csv_exclusive(out_dir / "substrate_test_ensemble.csv",
                           ("isoform", "ik", "label", "in_pool", "p_mean"), out_rows)
    manifest = {
        "decision": "D055", "mode": "test", "n_members": len(results), "input_sha256": hashes,
        "winners": winners["winners"], "script_sha256": td.sha256_file(__file__),
        "summary": summary, "hostname": socket.gethostname(),
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"]} for r in results],
        "note": "scored once with winners frozen from the development matrix alone; ensemble mean over 75 members",
        "outputs": ["substrate_test_ensemble.csv"] + [f"substrate_test_member_probs_{i}.npy" for i in ISOFORMS],
    }
    td.write_json_exclusive(out_dir / "substrate_test_summary.json", manifest)
    return manifest


# ---------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    split = sub.add_parser("split", help="union table and shared scaffold-grouped split; no model")
    for name in ("config", "config-sha256", "tdc-dir", "ni-dir", "pool-csv", "out-dir"):
        split.add_argument(f"--{name}", required=True)

    def model_args(p, race=False):
        for name in ("config", "config-sha256", "substrate-dir", "structures-dev-sha256", "folds-sha256",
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

    test = sub.add_parser("test", help="sealed test scoring with frozen winners (separate authorized step)")
    model_args(test)
    for name in ("winners-config", "winners-config-sha256", "structures-test", "structures-test-sha256"):
        test.add_argument(f"--{name}", required=True)
    test.add_argument("--authorize-test-scoring", action="store_true")
    args = parser.parse_args(argv)

    if args.mode == "split":
        report = run_split(args)
        print(json.dumps({"isoforms": report["isoforms"], "output_sha256": report["output_sha256"]}, default=str))
        return 0
    if args.mode == "race":
        result = run_race(args)
        print(json.dumps(result.get("selection", result), default=str))
        return 0
    result = run_test(args)
    print(json.dumps(result["summary"], default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
