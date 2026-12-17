"""P-gp substrate head (victim side): split, encoder gate, one-member smoke/timing and development race
(D072, Tripwire-CYP-017).

Subcommands
  split   No model. Reads the pinned Esposito file (SHA-256 checked against the frozen config), verifies the
          deposited row count and the ER-versus-label rule, applies the D055 hygiene, reconciles the cleaning
          counts against the config's expected values, flags the review records, builds the D055 scaffold-grouped
          split (sealed holdout from small groups only, 5 x 5 development matrix), verifies group integrity and
          per-class support of the holdout and all 25 folds, reports connectivity-block overlap against the
          permitted structure-only files and checks the candidate substrate list. Before the split it removes every
          row whose connectivity block matches a protected sealed partition or protected structure file, the
          reference panel or an independently supported candidate positive (union counted once); pool and
          development-manifest matches are reported only. Stops, writing nothing, if the source, the counts, the
          class support or the structure checks fail, or if overlap with a purged source remains after the purge.
  gate    Frozen encoder of one cell: build, reference gate against the saved predictions, embed the development
          structures, state hash before and after. No fitting.
  race    Development matrix only: for each of the 75 members (or one, with --smoke-cell or --timing-only-cell) it
          takes the frozen updated-T121 encoder of the matching cell (reference gate, state hash before and
          after), embeds the development structures and fits A (class-weighted L2 logistic grid on the embedding),
          B (LightGBM on ECFP4), C (LightGBM on the embedding) and D (single-output head on the embedding). The
          winner is the arm with the highest mean validation AUPRC with prevalence beside it; an exact tie goes to
          the earlier arm in the order A, B, C, D. Never loads the holdout table.

There is no cutoff-choosing mode: `tradeoff` only tabulates the race's out-of-fold development predictions and chooses nothing. No defaults for paths, tolerances or accelerators.
Every output goes into a new, empty directory. The scientific constants live in the frozen config, whose SHA-256 is
required on the command line. The member machinery (encoder build, reference gate, embedding, member selection) is
`sub_run`'s, unchanged; the head is `pgp_head`'s, unchanged.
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

import pgp_head as ph  # noqa: E402
import pgpsub_data as pd  # noqa: E402
import sub_data as sd  # noqa: E402
import sub_head as sh  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

PgpSubStop = sr.SubStop
CANDIDATES = ("A", "B", "C", "D")
EXIT_DECISION_REQUIRED = 3

METRIC_COLUMNS = (
    "cell_index", "repetition", "fold", "seed", "arm", "n_train", "n_train_pos", "n_val", "n_val_pos",
    "auprc", "auroc", "n_val_excl_pool", "n_val_pos_excl_pool", "auprc_excl_pool", "train_auprc", "train_auroc",
    "detail",
)
PRED_COLUMNS = ("cell_index", "arm", "ik", "label", "p")
BIAS_NOTE = ("All development-matrix numbers are selection-biased (best l2 of the grid for arm A and best of four "
             "arms). No unbiased figure exists until a separately authorized holdout step.")
SD_NOTE = "SDs are descriptive across members; folds overlap, so they are not independent-sample intervals."

verify_hash = sr.verify_hash
arm_of = sr.arm_of

SPLIT_KEYS = ("test_fraction", "large_group_min", "test_seed", "dev_folds", "dev_repetitions", "dev_fold_seed_base")


def load_config(path, expected_sha256: str) -> dict:
    sr.verify_hash("config", path, expected_sha256)
    cfg = td.read_json(path)
    for key in ("sources", "split", "members", "arms", "shared_head", "selection", "overlap", "candidate_list"):
        if key not in cfg:
            raise PgpSubStop(f"Config is missing '{key}'.")
    src = cfg["sources"]["esposito"]
    undone = [k for k in ("sha256", "columns", "label_map") if not src.get(k)]
    if undone or not src.get("license", {}).get("permits_use"):
        raise PgpSubStop(f"The config is a draft: Esposito pin fields not set: {undone}; license permits_use "
                         f"{src.get('license', {}).get('permits_use')!r}.")
    if tuple(cfg["selection"]["candidate_order"]) != CANDIDATES:
        raise PgpSubStop("Config candidate_order must be A, B, C, D.")
    sh.validate_cfg(cfg["shared_head"])
    for name in ("B", "C"):
        ta.validate_spec({"kind": cfg["arms"][name]["kind"], "params": cfg["arms"][name]["params"]})
    if cfg["arms"]["A"].get("class_weight") != "balanced":
        raise PgpSubStop("Arm A must carry class_weight 'balanced' (class-weighted logistic).")
    if not cfg["arms"]["A"]["l2_grid"]:
        raise PgpSubStop("Arm A needs an l2 grid.")
    if "threshold" in cfg or "cutoff_value" in cfg:
        raise PgpSubStop("The config must not carry a threshold or cutoff.")
    return cfg


def arm_labels(cfg) -> list:
    """Every fitted (arm, hyperparameter) label: A@<l2> for each l2, then B, C, D."""
    return [f"A@{l2:g}" for l2 in cfg["arms"]["A"]["l2_grid"]] + ["B", "C", "D"]


# ------------------------------------------------------------------------------ split mode
def _read_column(path, column: str) -> list:
    return [row[column] for row in td.read_csv_rows(path)]


def build_references(cfg, repo_root, panel_csv, hashes: dict, info_fn=sd.structure_info):
    """Reference blocks from the permitted manifests only. Returns (references, notes, pool_ik14)."""
    ov, root = cfg["overlap"], Path(repo_root)
    refs, notes, pool_ik14 = [], {"unparseable": {}}, set()
    for pool in ov["training_pools"]:
        path = root / pool["file"]
        hashes[f"pool:{pool['name']}"] = verify_hash(pool["name"], path, pool["sha256"])
        got = pd.blocks_from_smiles(_read_column(path, pool["smiles_column"]), info_fn)
        notes["unparseable"][pool["name"]] = got["n_unparseable"]
        refs.append(pd.make_reference(pool["name"], pd.KIND_POOL, got["blocks"], got["blocks"]))
        if pool["sha256"] == cfg["pool_overlap_reference"]["sha256"]:
            pool_ik14 = set(got["blocks"])
    if not pool_ik14:
        raise PgpSubStop("The inhibition pool in the overlap list does not match pool_overlap_reference.")
    for man in ov["manifests"]:
        path = root / man["file"]
        hashes[f"manifest:{man['name']}"] = verify_hash(man["name"], path, man["sha256"])
        part_of = pd.blocks_from_manifest(path)
        sealed = {b for b, p in part_of.items() if p in man["sealed_part_values"]}
        refs.append(pd.make_reference(man["name"] + ".development", pd.KIND_MANIFEST_DEV, set(part_of) - sealed))
        refs.append(pd.make_reference(man["name"] + ".sealed", pd.KIND_PROTECTED, sealed))
    for key, kind in (("protected_structure_files", pd.KIND_PROTECTED),
                      ("report_only_test_structure_files", pd.KIND_TEST_STRUCTURES)):
        for ext in ov.get(key, []):
            path = root / ext["file"]
            hashes[f"{key}:{ext['name']}"] = verify_hash(ext["name"], path, ext["sha256"])
            smiles = _read_column(path, ext["smiles_column"])
            if "expected_rows" in ext and len(smiles) != ext["expected_rows"]:
                raise PgpSubStop(f"{ext['name']}: {len(smiles)} rows, expected {ext['expected_rows']}.")
            got = pd.blocks_from_smiles(smiles, info_fn)
            notes["unparseable"][ext["name"]] = got["n_unparseable"]
            refs.append(pd.make_reference(ext["name"], kind, got["blocks"], got["blocks"]))
    for pm in ov.get("report_only_partition_map_files", []):
        sfile, mfile = root / pm["structure_file"], root / pm["map_file"]
        hashes[f"partition_structures:{pm['name']}"] = verify_hash(pm["name"] + " structures", sfile, pm["structure_sha256"])
        hashes[f"partition_map:{pm['name']}"] = verify_hash(pm["name"] + " map", mfile, pm["map_sha256"])
        smiles_of = {r[pm["id_column"]]: r[pm["smiles_column"]] for r in td.read_csv_rows(sfile)}   # id and SMILES only
        by_part = {}
        for r in td.read_csv_rows(mfile):
            by_part.setdefault(r[pm["map_partition_column"]], []).append(r)
        for part, expected in pm["partitions"].items():
            members = by_part.get(part, [])
            if len(members) != expected:
                raise PgpSubStop(f"{pm['name']} {part}: {len(members)} map rows, expected {expected}.")
            got = pd.blocks_from_smiles([smiles_of[m[pm["id_column"]]] for m in members], info_fn)
            raw = {m[pm["map_inchikey_column"]][:14] for m in members}
            notes["unparseable"][f"{pm['name']}_{part}"] = got["n_unparseable"]
            refs.append(pd.make_reference(f"{pm['name']}_{part}", pd.KIND_TEST_STRUCTURES, got["blocks"], got["blocks"]))
            refs.append(pd.make_reference(f"{pm['name']}_{part}.map_inchikey_blocks", pd.KIND_TEST_STRUCTURES, raw))
    panel = ov["panel"]
    hashes["panel"] = verify_hash(panel["name"], panel_csv, panel["sha256"])
    panel_rows = td.read_csv_rows(panel_csv)
    blocks, full, display, bad = set(), {}, {}, 0
    for r in panel_rows:                       # only the name and SMILES columns are accessed
        info = info_fn(r[panel["smiles_column"]])
        if info is None:
            bad += 1
            continue
        blocks.add(info["ik14"])
        full.setdefault(info["ik14"], set()).add(info["ik"])
        display[info["ik14"]] = r[panel["name_column"]]
    notes["unparseable"][panel["name"]] = bad
    notes["panel_rows"] = len(panel_rows)
    refs.append(pd.make_reference(panel["name"], pd.KIND_PANEL, blocks, full, display))
    return refs, notes, pool_ik14


def render_split_markdown(report: dict) -> str:
    c = report["cleaning"]
    lines = ["# P-gp substrate split report (D072, Tripwire-CYP-017)", "",
             f"Structures {report['n_structures']}, compounds {report['n_compounds']} (InChIKey connectivity), "
             f"groups {report['n_groups']}; holdout {report['n_holdout_compounds']} compounds, development "
             f"{report['n_dev_compounds']}.", "",
             f"- deposited rows: {c['source_rows']}; ER check consistent: {c['source_check']['consistent']}",
             f"- cleaned structures before the purge: {c['kept']['n']} ({c['kept']['substrates']} substrates, {c['kept']['nonsubstrates']} non-substrates); after the purge: {c['kept_after_purge']['n']} ({c['kept_after_purge']['substrates']} substrates, {c['kept_after_purge']['nonsubstrates']} non-substrates)"]
    for reason, d in sorted(c["drops"].items()):
        lines.append(f"  - {reason}: {d['n']} rows ({d['positives']} substrates)")
    lines.append(f"- reconciliation with expected counts: {c['reconciliation'] or 'all match'}")
    for part in ("dev", "holdout"):
        d = report["by_part"][part]
        lines.append(f"- {part}: {d['n']} structures ({d['substrates']} substrates, {d['nonsubstrates']} non-substrates)")
    p = report["purge"]["summary"]
    lines += ["", "Purge before the split (connectivity blocks; protected, panel and reserved references):",
              f"- before {p['before']['n']} rows ({p['before']['substrates']} substrates, {p['before']['nonsubstrates']} "
              f"non-substrates); union {p['union_unique_blocks']} unique blocks, {p['rows_removed']['n']} rows removed "
              f"({p['rows_removed']['substrates']} substrates, {p['rows_removed']['nonsubstrates']} non-substrates); "
              f"after {p['after']['n']} rows ({p['after']['substrates']} substrates, {p['after']['nonsubstrates']} "
              f"non-substrates); blocks shared between sources counted once: {p['shared_blocks_counted_once']}"]
    for name, v in p["per_source"].items():
        lines.append(f"  - {name} [{v['kind']}]: {v['unique_blocks']} blocks, {v['n']} rows "
                     f"({v['substrates']} substrates, {v['nonsubstrates']} non-substrates)")
    f = report["fold_support"]
    lines += ["", f"- development folds (25): validation n {f['n_min']} to {f['n_max']}; substrates {f['pos_min']} to "
              f"{f['pos_max']}; non-substrates {f['neg_min']} to {f['neg_max']}; groups per fold {f['groups_min']} to "
              f"{f['groups_max']}", "", "Overlap (connectivity blocks; report only):"]
    for name, o in report["overlap"]["references"].items():
        lines.append(f"- {name} [{o['kind']}]: {o['n_new_compounds_overlapping']} new compounds "
                     f"(dev {o['by_part']['dev']}, holdout {o['by_part']['holdout']})")
    lines += ["", f"Remaining overlap with purged sources (must be zero): {report['remaining_purge_overlap']}.",
              f"Decision required for overlap: {report['overlap']['decision_required_for'] or 'none'}.",
              f"Audit complete: {report['audit_complete']}. Not checked: {report['not_checked']}. "
              f"Proxy checks only: {report['proxy_checks']}. Out of scope: {report['out_of_scope']}", "",
              "No label-based stratification or balancing was used.", ""]
    return "\n".join(lines)


def run_split(args, info_fn=sd.structure_info) -> dict:
    cfg = load_config(args.config, args.config_sha256)
    src = cfg["sources"]["esposito"]
    hashes = {"config": args.config_sha256}
    path = Path(args.esposito_dir) / src["file"]
    hashes["source_esposito"] = verify_hash("source esposito", path, src["sha256"])
    rows = pd.read_esposito_rows(path, src["columns"], src["label_map"])
    check = pd.check_source(rows, src["expected"]["source_rows"], src["er_substrate_min"], src["er_nonsubstrate_max"])
    if not check["consistent"]:
        raise PgpSubStop("Source check failed (rows or ER versus label); nothing written: "
                         + json.dumps({k: v for k, v in check.items() if k not in ("missing_er",)}, default=str))
    kept, drops = pd.build_table(rows, info_fn)
    detail = pd.hygiene_detail(rows, info_fn)
    mismatch = pd.reconcile(src["expected"], len(rows), detail, kept)
    if mismatch:
        raise PgpSubStop("Cleaning counts do not reconcile with the expected values; nothing written: " + "; ".join(mismatch))
    flags = pd.review_flags(rows, kept, src["review_records"], info_fn)

    refs, ref_notes, pool_ik14 = build_references(cfg, args.repo_root, args.panel_csv, hashes, info_fn)
    cand_path = Path(args.candidate_csv)
    hashes["candidate_list"] = verify_hash("candidate list", cand_path, cfg["candidate_list"]["sha256"])
    candidates = pd.read_candidate_list(cand_path)
    if cfg["candidate_list"].get("reserve_rule") != "evidence_tier_headline":
        raise PgpSubStop("Config candidate_list.reserve_rule must be 'evidence_tier_headline'.")
    ev = cfg["candidate_list"]["evidence"]
    ev_path = Path(args.repo_root) / ev["file"]
    hashes["candidate_evidence"] = verify_hash("candidate evidence", ev_path, ev["sha256"])
    evidence = pd.read_candidate_evidence(ev_path, candidates)
    reference_check = pd.reference_check_set(candidates, kept, evidence, info_fn)
    res_blocks, res_display = pd.reserved_candidate_blocks(candidates, evidence, info_fn)
    refs.append(pd.make_reference("headline_candidate_positives", pd.KIND_RESERVED, res_blocks, res_blocks, res_display))
    kept_before_purge = kept
    kept, purge = pd.purge_by_blocks(kept, refs)
    if not kept:
        raise PgpSubStop("The purge removed every row; nothing written.")
    structures, compounds = pd.build_structures(kept, pool_ik14)
    sp = cfg["split"]
    test_ids = sd.assign_test(compounds, sp["test_fraction"], sp["large_group_min"], sp["test_seed"])
    dev_ids = set(compounds) - test_ids
    part_of = {cid: ("holdout" if cid in test_ids else "dev") for cid in compounds}
    folds = sd.assign_dev_folds(compounds, dev_ids, sp["dev_folds"], sp["dev_repetitions"], sp["dev_fold_seed_base"])
    dev_structs = [s for s in structures if s["compound_id"] in dev_ids]
    holdout_structs = [s for s in structures if s["compound_id"] in test_ids]
    verify = pd.verify_split(compounds, part_of, folds, sp["large_group_min"], sp["dev_folds"])
    if verify["groups_spanning_parts"] or verify["large_groups_in_holdout"] or verify["fold_violations"]:
        raise PgpSubStop(f"Split structure check failed; nothing written: {verify}")
    table = pd.fold_table(dev_structs, compounds, folds, sp["dev_folds"])
    holdout_counts = pd.class_counts(holdout_structs)
    bad = pd.class_support_failures(table, holdout_counts)
    if bad:
        raise PgpSubStop(f"Class support failed; the split is not altered; nothing written: {bad[:6]}")
    overlap = pd.overlap_report(structures, part_of, refs)
    remaining = {r["name"]: overlap["references"][r["name"]]["n_new_compounds_overlapping"]
                 for r in refs if r["kind"] in pd.PURGE_KINDS}
    if any(remaining.values()):
        raise PgpSubStop(f"Overlap with a purged source remains after the purge; nothing written: {remaining}")

    out_dir = tr.new_output_dir(args.out_dir)
    pos = sorted(r["validation_pos"] for r in table)
    neg = sorted(r["validation_neg"] for r in table)
    cleaning = {
        "source_rows": len(rows), "source_check": check, "drops": drops, "hygiene_detail": detail,
        "kept": {"n": len(kept_before_purge), "substrates": sum(r["label"] for r in kept_before_purge),
                 "nonsubstrates": len(kept_before_purge) - sum(r["label"] for r in kept_before_purge)},
        "kept_after_purge": {"n": len(kept), "substrates": sum(r["label"] for r in kept),
                             "nonsubstrates": len(kept) - sum(r["label"] for r in kept)},
        "reconciliation": mismatch, "review_flags": flags,

        "er_orientation_stated": src.get("er_orientation_stated"),
        "er_orientation_note": "ER is reported as deposited; the label rule is verified (substrates >= "
                               f"{src['er_substrate_min']}, non-substrates <= {src['er_nonsubstrate_max']}), never reapplied or flipped",
    }
    report = {
        "decision": "D072", "mode": "split", "input_sha256": hashes,
        "n_structures": len(structures), "n_compounds": len(compounds), "n_groups": verify["n_groups"],
        "n_holdout_compounds": len(test_ids), "n_dev_compounds": len(dev_ids), "verify": verify,
        "by_part": {"dev": pd.class_counts(dev_structs), "holdout": holdout_counts},
        "fold_support": {"n_min": min(r["validation"] for r in table), "n_max": max(r["validation"] for r in table),
                         "pos_min": pos[0], "pos_max": pos[-1], "neg_min": neg[0], "neg_max": neg[-1],
                         "groups_min": min(r["n_groups"] for r in table), "groups_max": max(r["n_groups"] for r in table),
                         "train_pos_min": min(r["train_pos"] for r in table),
                         "train_neg_min": min(r["train_neg"] for r in table)},
        "split_config": {k: sp[k] for k in SPLIT_KEYS}, "cleaning": cleaning,
        "overlap": {k: v for k, v in overlap.items() if k != "by_compound"}, "overlap_notes": ref_notes,
        "purge": {"summary": purge["summary"], "n_detail_rows": len(purge["detail"])},
        "remaining_purge_overlap": remaining, "reference_check": reference_check,
        "not_checked": cfg["overlap"]["not_checked"], "proxy_checks": cfg["overlap"]["proxy_checks"],
        "out_of_scope": cfg["overlap"]["out_of_scope"],
        "audit_complete": not cfg["overlap"]["not_checked"] and not cfg["overlap"]["proxy_checks"],
        "no_label_balancing": True,
        "script_sha256": td.sha256_file(__file__), "data_script_sha256": td.sha256_file(SCRIPT_DIR / "pgpsub_data.py"),
        "sub_data_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_data.py"), "hostname": socket.gethostname(),
    }
    td.write_csv_exclusive(out_dir / "structures_dev.csv", pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in dev_structs])
    td.write_csv_exclusive(out_dir / "structures_holdout.csv", pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in holdout_structs])
    td.write_csv_exclusive(
        out_dir / "dev_fold_assignments.csv", pd.FOLD_COLUMNS,
        [{"repetition": rep, "compound_id": cid, "fold": fold}
         for rep, assignment in sorted(folds.items()) for cid, fold in sorted(assignment.items())])
    td.write_csv_exclusive(
        out_dir / "compounds.csv", pd.COMPOUND_COLUMNS,
        [{"compound_id": cid, "group": c["group"], "part": part_of[cid],
          "n_structures": len(c["structures"]), "in_pool": c["in_pool"]} for cid, c in sorted(compounds.items())])
    td.write_csv_exclusive(out_dir / "dev_fold_support.csv", pd.FOLD_TABLE_COLUMNS, table)
    td.write_csv_exclusive(
        out_dir / "overlap_by_compound.csv", ("compound_id", "part", "references"),
        [{"compound_id": c, "part": part_of[c], "references": ";".join(names)}
         for c, names in sorted(overlap["by_compound"].items())])
    td.write_csv_exclusive(out_dir / "purge_detail.csv",
                           ("block", "sources", "esposito_ids", "n", "substrates", "nonsubstrates"), purge["detail"])
    td.write_json_exclusive(out_dir / "cleaning_report.json", cleaning)
    td.write_json_exclusive(out_dir / "split_report.json", report)
    with open(out_dir / "split_report.md", "x") as handle:
        handle.write(render_split_markdown(report))
    names = ("structures_dev.csv", "structures_holdout.csv", "dev_fold_assignments.csv", "compounds.csv",
             "dev_fold_support.csv", "overlap_by_compound.csv", "purge_detail.csv", "cleaning_report.json",
             "split_report.json")
    report["output_sha256"] = {n: td.sha256_file(out_dir / n) for n in names}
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
    y = np.array([s["labels"][pd.ENDPOINT] for s in train], dtype=int)
    if len(np.unique(y)) < 2:
        raise PgpSubStop("Training fold lacks a class.")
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
            raise PgpSubStop("Head: empty fit or inner-validation set.")

        def y_of(structs):
            return np.array([s["labels"][pd.ENDPOINT] for s in structs], dtype=float)

        fitted = ph.fit_pgp_head(features("embedding", fit_s), y_of(fit_s), features("embedding", in_s),
                                 y_of(in_s), head_cfg, seed, torch_threads)
        out["D"] = {"info": {"n_train": len(train), "n_train_pos": int(y.sum()),
                             "detail": f"best_epoch={fitted['best_epoch']};epochs_run={fitted['epochs_run']}"},
                    "pred": {name: fitted["predict"](features("embedding", structs)) if structs else np.empty(0)
                             for name, structs in eval_sets.items()}}
    return out


def metric_row(member, lab, info, val, p, train=None, p_train=None) -> dict:
    """One row per member and arm label. The train_* columns are in-sample metrics on the member's own training
    fold (the same fitted head), reported beside the validation metrics to show fit versus generalization."""
    y = np.array([s["labels"][pd.ENDPOINT] for s in val], dtype=int)
    m = td.binary_metrics(y, p)
    mt = (td.binary_metrics(np.array([s["labels"][pd.ENDPOINT] for s in train], dtype=int), p_train)
          if train is not None else {"auprc": float("nan"), "auroc": float("nan")})
    keep = np.array([s["in_pool"] == 0 for s in val], dtype=bool)
    mx = td.binary_metrics(y[keep], p[keep]) if keep.any() else td.binary_metrics([], [])
    return {
        "cell_index": member["cell_index"], "repetition": member["repetition"], "fold": member["fold"],
        "seed": member["seed"], "arm": lab, "n_train": info["n_train"], "n_train_pos": info["n_train_pos"],
        "n_val": m["n"], "n_val_pos": m["n_pos"], "auprc": m["auprc"], "auroc": m["auroc"],
        "n_val_excl_pool": mx["n"], "n_val_pos_excl_pool": mx["n_pos"], "auprc_excl_pool": mx["auprc"],
        "train_auprc": mt["auprc"], "train_auroc": mt["auroc"], "detail": info["detail"],
    }


# --------------------------------------------------------------------- race summary (pure)
def summarize(rows, cfg) -> dict:
    """Per candidate: mean AUPRC over members, with prevalence beside it and AUPRC minus prevalence.
    Arm A reports its best l2 (exact tie to the larger l2). Stops on an undefined AUPRC or a wrong count."""
    n_members = cfg["members"]["n_members"]
    entry, l2_means = {}, {}

    def block(sel, lab):
        stats = td.mean_sd([r["auprc"] for r in sel])
        if stats["n_undefined"] > 0:
            raise PgpSubStop(f"{lab}: undefined AUPRC in {stats['n_undefined']} members.")
        prevalence = float(np.mean([r["n_val_pos"] / r["n_val"] for r in sel]))
        train_stats = td.mean_sd([r["train_auprc"] for r in sel])
        gap = td.mean_sd([r["train_auprc"] - r["auprc"] for r in sel])
        return {"label": lab, "auprc": stats, "auroc": td.mean_sd([r["auroc"] for r in sel]),
                "train_auprc": train_stats, "train_minus_val_auprc": gap,
                "auprc_excl_pool": td.mean_sd([r["auprc_excl_pool"] for r in sel]),
                "prevalence": prevalence, "auprc_minus_prevalence": stats["mean"] - prevalence}

    for lab in arm_labels(cfg):
        sel = [r for r in rows if r["arm"] == lab]
        if len(sel) != n_members:
            raise PgpSubStop(f"{lab}: {len(sel)} members, expected {n_members}.")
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
            "selection_biased": True}


def fine_tune_trigger(summary) -> dict:
    """Reported only (D056 section 4 carried over): the frozen-encoder arms (A, C, D) all lose to ECFP4 (B)."""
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


def smoke_checks(rows, preds, val, cfg, n_arm_labels: int) -> dict:
    """Round-trip checks on a one-member write: counts, finite probabilities in [0, 1], labels equal the table."""
    expect = len(val) * n_arm_labels
    label_of = {s["ik"]: s["labels"][pd.ENDPOINT] for s in val}
    p = np.array([float(r["p"]) for r in preds]) if preds else np.empty(0)
    return {"metric_rows": len(rows), "metric_rows_expected": n_arm_labels,
            "prediction_rows": len(preds), "prediction_rows_expected": expect,
            "probabilities_finite_in_unit_interval": bool(len(p) and np.isfinite(p).all() and (p >= 0).all() and (p <= 1).all()),
            "labels_equal_structures": bool(all(int(r["label"]) == label_of[r["ik"]] for r in preds)),
            "all_defined_auprc": bool(all(r["auprc"] == r["auprc"] for r in rows))}


# ------------------------------------------------------------------------------ run setup
def load_dev(args, cfg):
    sdir = Path(args.pgpsub_split_dir)
    hashes = {
        "config": args.config_sha256,
        "structures_dev": verify_hash("structures_dev", sdir / "structures_dev.csv", args.structures_dev_sha256),
        "dev_fold_assignments": verify_hash("dev_fold_assignments", sdir / "dev_fold_assignments.csv", args.folds_sha256),
        "dataset": verify_hash("dataset", args.dataset, args.dataset_sha256),
        "original_split": verify_hash("original_split", args.original_split, args.original_split_sha256),
    }
    dev = pd.read_structures(sdir / "structures_dev.csv")
    folds = sd.read_folds(sdir / "dev_fold_assignments.csv")
    reps = cfg["split"]["dev_repetitions"]
    if set(folds) != set(range(1, reps + 1)):
        raise PgpSubStop("Fold assignments do not cover the configured repetitions.")
    for rep, assignment in folds.items():
        if {s["compound_id"] for s in dev} != set(assignment):
            raise PgpSubStop(f"Repetition {rep}: fold assignments do not match the development compounds.")
    return dev, folds, hashes


def run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup, fit=True):
    ordered = sorted({s["SMILES"] for s in dev})
    emb = sr.embed_member(ops, builder, member, args, ordered, tp)
    train, val = sr.split_by_fold(dev, folds, member)
    fitted = {}
    if fit:
        t3 = time.time()
        fitted = fit_member(cfg, member, train, {"val": val, "train": train}, sr.make_lookup(ordered, emb["matrix"]), fp_lookup,
                            args.lgbm_threads, args.torch_threads, compounds=compounds)
        emb["timing"]["head_seconds"] = time.time() - t3
    emb["timing"]["member_seconds"] = time.time() - emb["t0"]
    return {"member": member, "gate": emb["gate"], "timing": emb["timing"], "state_sha256": emb["state_sha256"],
            "embedding_dim": int(emb["matrix"].shape[1]), "n_embedded": len(ordered), "fitted": fitted, "val": val, "train": train}


def _setup(args, ops, builder):
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = load_dev(args, cfg)
    members = sr.select_members(args, cfg, tp)
    ops = tp.load_ops() if ops is None else ops
    return tp, builder, cfg, out_dir, dev, folds, hashes, members, ops


def _pick_cell(members, cell, flag):
    chosen = [m for m in members if m["cell_index"] == cell]
    if not chosen:
        raise PgpSubStop(f"{flag} {cell} is not a member cell.")
    return chosen


# --------------------------------------------------------------------------------- gate mode
def run_gate(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PgpSubStop("Encoder inference is not authorized.")
    tp, builder, cfg, out_dir, dev, folds, hashes, members, ops = _setup(args, ops, builder)
    member = _pick_cell(members, args.cell, "--cell")[0]
    r = run_member(ops, builder, member, args, cfg, tp, dev, folds, sr.compounds_from(dev), None, fit=False)
    record = {"decision": "D072", "mode": "gate", "cell_index": member["cell_index"], "repetition": member["repetition"],
              "fold": member["fold"], "seed": member["seed"], "gate": r["gate"], "state_sha256": r["state_sha256"],
              "checkpoint_sha256": member["checkpoint_sha256"], "embedding_dim": r["embedding_dim"],
              "n_embedded": r["n_embedded"], "timing": r["timing"], "n_members_selected": len(members),
              "batch_size": args.batch_size, "accelerator": args.accelerator, "hostname": socket.gethostname(),
              "input_sha256": hashes, "holdout_file_loaded": False, "fitted": False}
    td.write_json_exclusive(out_dir / f"pgpsub_gate_cell_{args.cell:03d}.json", record)
    return record


# -------------------------------------------------------------------------------- race mode
def run_race(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PgpSubStop("The P-gp substrate race on the frozen encoders is not authorized.")
    one = [(f, v) for f, v in (("--timing-only-cell", args.timing_only_cell), ("--smoke-cell", args.smoke_cell))
           if v is not None]
    if len(one) > 1:
        raise PgpSubStop("Give at most one of --timing-only-cell and --smoke-cell.")
    tp, builder, cfg, out_dir, dev, folds, hashes, members, ops = _setup(args, ops, builder)
    compounds = sr.compounds_from(dev)
    if one:
        members = _pick_cell(members, one[0][1], one[0][0])
    fp_lookup = ta.make_fingerprint_lookup()
    import lightgbm

    results, started = [], time.time()
    for member in members:
        results.append(run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup))
    rows, preds = [], []
    for r in results:
        for lab, f in sorted(r["fitted"].items()):
            rows.append(metric_row(r["member"], lab, f["info"], r["val"], f["pred"]["val"],
                                   r["train"], f["pred"]["train"]))
            for s, p in zip(r["val"], f["pred"]["val"]):
                preds.append({"cell_index": r["member"]["cell_index"], "arm": lab, "ik": s["ik"],
                              "label": s["labels"][pd.ENDPOINT], "p": f"{p:.8f}"})
    common = {"decision": "D072", "input_sha256": hashes, "holdout_file_loaded": False,
              "script_sha256": td.sha256_file(__file__),
              "data_script_sha256": td.sha256_file(SCRIPT_DIR / "pgpsub_data.py"),
              "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
              "torch_threads": args.torch_threads, "accelerator": args.accelerator,
              "hostname": socket.gethostname(), "batch_size": args.batch_size}
    if one:
        r = results[0]
        n = cfg["members"]["n_members"]
        td.write_csv_exclusive(out_dir / "pgpsub_one_member_metrics.csv", METRIC_COLUMNS, rows)
        td.write_csv_exclusive(out_dir / "pgpsub_one_member_val_predictions.csv", PRED_COLUMNS, preds)
        back_rows = td.read_csv_rows(out_dir / "pgpsub_one_member_metrics.csv")
        back_preds = td.read_csv_rows(out_dir / "pgpsub_one_member_val_predictions.csv")
        for b in back_rows:
            b["auprc"] = float(b["auprc"])
        record = dict(common, **{
            "mode": "race_timing_only" if one[0][0] == "--timing-only-cell" else "race_smoke",
            "cell_index": r["member"]["cell_index"], "timing": r["timing"],
            "per_member_seconds": r["timing"]["member_seconds"], "n_members": n,
            "extrapolated_total_seconds": r["timing"]["member_seconds"] * n,
            "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
            "requested_wall_seconds": args.requested_wall_seconds, "gate": r["gate"],
            "state_sha256": r["state_sha256"], "embedding_dim": r["embedding_dim"], "n_embedded": r["n_embedded"],
            "smoke_checks": smoke_checks(back_rows, back_preds, r["val"], cfg, len(arm_labels(cfg))),
            "total_seconds_including_setup": time.time() - started})
        if args.requested_wall_seconds is not None:
            record["extrapolated_fraction_of_requested_wall"] = record["extrapolated_total_seconds"] / args.requested_wall_seconds
            record["fits_requested_wall"] = bool(record["extrapolated_total_seconds"] < args.requested_wall_seconds)
        td.write_json_exclusive(out_dir / f"pgpsub_{'timing' if one[0][0] == '--timing-only-cell' else 'smoke'}_cell_{one[0][1]:03d}.json", record)
        return record
    summary = summarize(rows, cfg)
    selection = select_winner(summary, cfg)
    td.write_csv_exclusive(out_dir / "pgpsub_race_member_metrics.csv", METRIC_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "pgpsub_race_val_predictions.csv", PRED_COLUMNS, preds)
    manifest = dict(common, **{
        "mode": "race", "n_members": len(results),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "pgp_head.py"),
        "sub_head_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_head.py"),
        "sub_run_script_sha256": td.sha256_file(SCRIPT_DIR / "sub_run.py"),
        "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
        "reference_tolerance": args.reference_tolerance, "summary": summary, "selection": selection,
        "fine_tune_trigger": fine_tune_trigger(summary), "paired_vs_arm_a": paired_vs_a(rows, summary),
        "bias_note": BIAS_NOTE, "sd_note": SD_NOTE,
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"],
                     "seconds": r["timing"]["member_seconds"]} for r in results],
        "member_seconds_total": float(sum(r["timing"]["member_seconds"] for r in results)),
        "outputs": ["pgpsub_race_member_metrics.csv", "pgpsub_race_val_predictions.csv"]})
    td.write_json_exclusive(out_dir / "pgpsub_race_summary.json", manifest)
    return manifest


# ------------------------------------------------------------------------------ tradeoff table
TRADEOFF_COLUMNS = ("cutoff", "n_flagged", "tp", "fp", "fn", "tn", "precision", "recall", "false_positive_rate",
                    "adj_precision_prev_0.2", "adj_precision_prev_0.1", "adj_precision_prev_0.05")
ASSUMED_PREVALENCES = (0.2, 0.1, 0.05)


def structure_scores(pred_rows, arm) -> list:
    """Pool one arm's out-of-fold predictions to one score per structure: the mean of its held-out predictions."""
    acc, label = {}, {}
    for r in pred_rows:
        if r["arm"] != arm:
            continue
        acc.setdefault(r["ik"], []).append(float(r["p"]))
        y = int(r["label"])
        if label.setdefault(r["ik"], y) != y:
            raise PgpSubStop(f"Conflicting labels for {r['ik']}.")
    if not acc:
        raise PgpSubStop(f"No predictions for arm {arm}.")
    return [(ik, float(np.mean(v)), label[ik], len(v)) for ik, v in sorted(acc.items())]


def tradeoff_table(scores) -> list:
    """One row per distinct pooled score, flagging structures with score >= cutoff. Counts, precision, recall and
    false-positive rate on the development matrix, plus report-only precision re-weighted to assumed prevalences.
    No floor, count or cutoff is applied or chosen here."""
    y = np.array([s[2] for s in scores], dtype=int)
    sc = np.array([s[1] for s in scores], dtype=float)
    n_pos, n_neg = int(y.sum()), int((1 - y).sum())
    if n_pos == 0 or n_neg == 0:
        raise PgpSubStop("Both classes are needed for the tradeoff table.")
    rows = []
    for c in sorted(set(sc.tolist()), reverse=True):
        flag = sc >= c
        tp, fp = int((flag & (y == 1)).sum()), int((flag & (y == 0)).sum())
        rec, fpr = tp / n_pos, fp / n_neg
        row = {"cutoff": repr(c), "n_flagged": tp + fp, "tp": tp, "fp": fp, "fn": n_pos - tp, "tn": n_neg - fp,
               "precision": tp / (tp + fp), "recall": rec, "false_positive_rate": fpr}
        for pi in ASSUMED_PREVALENCES:
            den = rec * pi + fpr * (1 - pi)
            row[f"adj_precision_prev_{pi:g}"] = rec * pi / den if den > 0 else float("nan")
        rows.append(row)
    return rows


def run_tradeoff(args) -> dict:
    race = Path(args.race_dir)
    for name, want in (("pgpsub_race_summary.json", args.summary_sha256), ("pgpsub_race_val_predictions.csv", args.predictions_sha256)):
        if td.sha256_file(race / name) != want:
            raise PgpSubStop(f"{name} does not match the supplied sha256.")
    summary = json.loads((race / "pgpsub_race_summary.json").read_text())
    if summary.get("holdout_file_loaded") is not False:
        raise PgpSubStop("The race summary does not record that the holdout was unloaded.")
    arm = summary["selection"]["label"]
    scores = structure_scores(td.read_csv_rows(race / "pgpsub_race_val_predictions.csv"), arm)
    table = tradeoff_table(scores)
    out_dir = tr.new_output_dir(args.out_dir)
    td.write_csv_exclusive(out_dir / "pgpsub_tradeoff_table.csv", TRADEOFF_COLUMNS, table)
    n_pos = sum(s[2] for s in scores)
    record = {"decision": "D072", "mode": "tradeoff", "arm": arm, "n_structures": len(scores), "n_positive": n_pos,
              "dev_prevalence": n_pos / len(scores), "n_table_rows": len(table),
              "predictions_per_structure": sorted({s[3] for s in scores}),
              "pooling": "mean of each structure's held-out predictions for the winning arm",
              "assumed_prevalences_report_only": list(ASSUMED_PREVALENCES),
              "input_sha256": {"race_summary": args.summary_sha256, "race_val_predictions": args.predictions_sha256},
              "script_sha256": td.sha256_file(__file__), "holdout_file_loaded": False,
              "chosen": None, "bias_note": BIAS_NOTE,
              "output_sha256": {"pgpsub_tradeoff_table.csv": td.sha256_file(out_dir / "pgpsub_tradeoff_table.csv")}}
    td.write_json_exclusive(out_dir / "pgpsub_tradeoff_summary.json", record)
    return record


# --------------------------------------------------------------------- scorer: fit-heads, score-holdout, evaluate
HEAD_ARM = "C"
SCORE_COLUMNS = ("ik", "compound_id", "group", "score", "flagged", "n_members")
MEMBER_SCORE_COLUMNS = ("cell_index", "ik", "p")
EVAL_COLUMNS = ("ik", "compound_id", "group", "score", "flagged", "label")
COMBINATION_RULE = "mean of the 75 member scores for a structure; flagged when the mean is at or above the cutoff"


def rule_cutoff(table, floor, min_flagged) -> dict:
    """The decided cutoff rule on the development tradeoff table: maximum recall subject to precision >= floor and
    at least min_flagged distinct flagged structures. An exact recall tie goes to the row with fewer flags. If no
    row qualifies the head stays research-only. Returns the stored row; the cutoff is its stored string."""
    ok = [r for r in table if float(r["precision"]) >= floor and int(r["n_flagged"]) >= min_flagged]
    if not ok:
        raise PgpSubStop("No cutoff qualifies: the head stays research-only.")
    best = max(float(r["recall"]) for r in ok)
    return min((r for r in ok if float(r["recall"]) == best), key=lambda r: int(r["n_flagged"]))


def fit_lgbm_head(params, x, y, seed, n_jobs):
    """The arm C LightGBM head, fitted exactly as tdi_arms.fit_head fits it, returning the model itself."""
    import lightgbm as lgb

    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=int)
    if len(np.unique(y)) < 2 or not np.isfinite(x).all():
        raise PgpSubStop("Head fit needs both classes and finite features.")
    model = lgb.LGBMClassifier(**params, random_state=int(seed), n_jobs=int(n_jobs), verbose=-1)
    model.fit(x, y)
    return model


def _booster_scores(path, x) -> np.ndarray:
    import lightgbm as lgb

    # num_threads=1: LightGBM's default OpenMP pool conflicts with torch's libomp in this process (segfault).
    return np.asarray(lgb.Booster(model_file=str(path)).predict(np.asarray(x, dtype=np.float64), num_threads=1),
                      dtype=np.float64)


def fit_heads_core(cfg, members, dev, folds, embed_fn, race_preds, race_members, tolerance, n_jobs, out_dir) -> list:
    """Refit the arm C head of each member on its training fold (dev only), check that it reproduces the saved
    out-of-fold predictions, save it and check that the saved file predicts the same. Returns the member records."""
    params = cfg["arms"][HEAD_ARM]["params"]
    ordered = sorted({s["SMILES"] for s in dev})
    heads_dir = Path(out_dir) / "heads"
    heads_dir.mkdir()
    records = []
    for member in members:
        emb = embed_fn(member, ordered)
        saved = race_members.get(member["cell_index"])
        if saved is None or saved["checkpoint_sha256"] != member["checkpoint_sha256"] \
                or saved["state_sha256"] != emb["state_sha256"]:
            raise PgpSubStop(f"Cell {member['cell_index']}: encoder checkpoint or state differs from the race record.")
        train, val = sr.split_by_fold(dev, folds, member)
        lookup = sr.make_lookup(ordered, emb["matrix"])
        y = np.array([s["labels"][pd.ENDPOINT] for s in train], dtype=int)
        model = fit_lgbm_head(params, lookup([s["SMILES"] for s in train]), y, member["seed"], n_jobs)
        xv = lookup([s["SMILES"] for s in val])
        p = model.predict_proba(xv)[:, 1].astype(np.float64)
        saved_ids = sorted(ik for (cell, ik) in race_preds if cell == member["cell_index"])
        val_ids = sorted(s["ik"] for s in val)
        if saved_ids != val_ids:
            raise PgpSubStop(f"Cell {member['cell_index']}: the saved race predictions cover different structures "
                             f"than the member's validation fold ({len(saved_ids)} saved, {len(val_ids)} in the fold).")
        diffs = [abs(float(pi) - race_preds[(member["cell_index"], s["ik"])]) for pi, s in zip(p, val)]
        if max(diffs) > tolerance:
            raise PgpSubStop(f"Cell {member['cell_index']}: refitted head does not reproduce the saved race "
                             f"predictions (max abs difference {max(diffs):.3e}, tolerance {tolerance:g}).")
        path = heads_dir / f"head_cell_{member['cell_index']:03d}.txt"
        model.booster_.save_model(str(path))
        reload_diff = float(np.max(np.abs(_booster_scores(path, xv) - p)))
        if reload_diff > 1e-12:
            raise PgpSubStop(f"Cell {member['cell_index']}: reloaded head differs from the fitted head ({reload_diff:.3e}).")
        records.append({"cell_index": member["cell_index"], "repetition": member["repetition"], "fold": member["fold"],
                        "seed": member["seed"], "checkpoint_sha256": member["checkpoint_sha256"],
                        "split_manifest_sha256": saved["split_manifest_sha256"], "state_sha256": emb["state_sha256"],
                        "gate": emb["gate"], "n_train": len(train), "n_val": len(val),
                        "head_file": f"heads/{path.name}", "head_sha256": td.sha256_file(path),
                        "repro_max_abs_diff": float(max(diffs)), "reload_max_abs_diff": reload_diff})
    return records


def _race_inputs(args):
    race = Path(args.race_dir)
    for name, want in (("pgpsub_race_summary.json", args.race_summary_sha256),
                       ("pgpsub_race_val_predictions.csv", args.race_predictions_sha256)):
        if td.sha256_file(race / name) != want:
            raise PgpSubStop(f"{name} does not match the supplied sha256.")
    summary = json.loads((race / "pgpsub_race_summary.json").read_text())
    if summary["selection"]["label"] != HEAD_ARM:
        raise PgpSubStop(f"The race winner is {summary['selection']['label']}, not {HEAD_ARM}; this scorer is for {HEAD_ARM}.")
    preds = {(int(r["cell_index"]), r["ik"]): float(r["p"])
             for r in td.read_csv_rows(race / "pgpsub_race_val_predictions.csv") if r["arm"] == HEAD_ARM}
    return summary, preds, {m["cell_index"]: m for m in summary["members"]}


def run_fit_heads(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PgpSubStop("Encoder inference is not authorized.")
    tp, builder, cfg, out_dir, dev, folds, hashes, members, ops = _setup(args, ops, builder)
    summary, preds, race_members = _race_inputs(args)
    table_path = Path(args.tradeoff_dir) / "pgpsub_tradeoff_table.csv"
    if td.sha256_file(table_path) != args.tradeoff_table_sha256:
        raise PgpSubStop("The tradeoff table does not match the supplied sha256.")
    row = rule_cutoff(td.read_csv_rows(table_path), args.precision_floor, args.min_flagged)
    started = time.time()
    records = fit_heads_core(cfg, members, dev, folds,
                             lambda m, o: sr.embed_member(ops, builder, m, args, o, tp), race_preds=preds,
                             race_members=race_members, tolerance=args.repro_tolerance, n_jobs=args.lgbm_threads,
                             out_dir=out_dir)
    import lightgbm

    manifest = {"decision": "D072", "mode": "fit_heads", "arm": HEAD_ARM, "n_members": len(records),
                "cutoff": row["cutoff"], "cutoff_rule": {
                    "rule": "maximum development recall subject to both constraints; exact recall tie goes to fewer flags",
                    "precision_floor": args.precision_floor, "min_flagged": args.min_flagged,
                    "tradeoff_table_sha256": args.tradeoff_table_sha256,
                    "row": {k: row[k] for k in ("n_flagged", "tp", "fp", "fn", "tn", "precision", "recall")}},
                "combination_rule": COMBINATION_RULE, "holdout_sha256_expected": args.holdout_sha256,
                "holdout_file_loaded": False, "reproduction_tolerance": args.repro_tolerance,
                "input_sha256": dict(hashes, race_summary=args.race_summary_sha256,
                                     race_val_predictions=args.race_predictions_sha256),
                "script_sha256": td.sha256_file(__file__),
                "data_script_sha256": td.sha256_file(SCRIPT_DIR / "pgpsub_data.py"),
                "arms_script_sha256": td.sha256_file(SCRIPT_DIR / "tdi_arms.py"),
                "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
                "batch_size": args.batch_size, "accelerator": args.accelerator, "hostname": socket.gethostname(),
                "reference_tolerance": args.reference_tolerance, "members": records,
                "seconds": time.time() - started}
    td.write_json_exclusive(out_dir / "pgpsub_scorer_manifest.json", manifest)
    return manifest


def read_holdout_unlabeled(path, sha256) -> list:
    """The holdout identity columns only. The label column is not read into any structure."""
    import csv

    if td.sha256_file(path) != sha256:
        raise PgpSubStop("The holdout file does not match the pinned sha256.")
    keep = ("ik", "compound_id", "SMILES", "group")
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if not set(keep) <= set(reader.fieldnames or ()):
            raise PgpSubStop("The holdout file lacks identity columns.")
        return [{k: row[k] for k in keep} for row in reader]


def score_core(manifest, manifest_dir, members, holdout, embed_fn, out_dir) -> dict:
    cutoff = float(manifest["cutoff"])
    by_cell = {m["cell_index"]: m for m in manifest["members"]}
    if [m["cell_index"] for m in members] != [m["cell_index"] for m in manifest["members"]]:
        raise PgpSubStop("The selected members differ from the scorer manifest.")
    ordered = sorted({r["SMILES"] for r in holdout})
    smiles = [r["SMILES"] for r in holdout]
    long_rows, columns, gates = [], [], []
    for member in members:
        rec = by_cell[member["cell_index"]]
        if rec["checkpoint_sha256"] != member["checkpoint_sha256"]:
            raise PgpSubStop(f"Cell {member['cell_index']}: checkpoint differs from the scorer manifest.")
        head = Path(manifest_dir) / rec["head_file"]
        if td.sha256_file(head) != rec["head_sha256"]:
            raise PgpSubStop(f"Cell {member['cell_index']}: head file hash differs from the scorer manifest.")
        emb = embed_fn(member, ordered)
        if emb["state_sha256"] != rec["state_sha256"]:
            raise PgpSubStop(f"Cell {member['cell_index']}: encoder state differs from the scorer manifest.")
        p = _booster_scores(head, sr.make_lookup(ordered, emb["matrix"])(smiles))
        if p.shape != (len(holdout),) or not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
            raise PgpSubStop(f"Cell {member['cell_index']}: scores are not finite probabilities.")
        columns.append(p)
        gates.append(emb["gate"])
        long_rows.extend({"cell_index": member["cell_index"], "ik": r["ik"], "p": repr(float(v))}
                         for r, v in zip(holdout, p))
    mean = np.mean(np.stack(columns, axis=0), axis=0)
    rows = [{"ik": r["ik"], "compound_id": r["compound_id"], "group": r["group"], "score": repr(float(s)),
             "flagged": int(float(s) >= cutoff), "n_members": len(columns)} for r, s in zip(holdout, mean)]
    td.write_csv_exclusive(Path(out_dir) / "pgpsub_holdout_member_scores.csv", MEMBER_SCORE_COLUMNS, long_rows)
    td.write_csv_exclusive(Path(out_dir) / "pgpsub_holdout_scores.csv", SCORE_COLUMNS, rows)
    return {"n_structures": len(rows), "n_members": len(columns), "n_flagged": sum(r["flagged"] for r in rows),
            "cutoff": manifest["cutoff"], "gates": gates}


def run_score_holdout(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True or args.authorize_holdout_scoring is not True:
        raise PgpSubStop("Holdout scoring needs both --authorize-inference and --authorize-holdout-scoring.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    ops = tp.load_ops() if ops is None else ops
    mdir = Path(args.scorer_manifest_dir)
    if td.sha256_file(mdir / "pgpsub_scorer_manifest.json") != args.scorer_manifest_sha256:
        raise PgpSubStop("The scorer manifest does not match the supplied sha256.")
    manifest = json.loads((mdir / "pgpsub_scorer_manifest.json").read_text())
    cfg = load_config(args.config, args.config_sha256)
    if manifest["input_sha256"]["config"] != args.config_sha256 or manifest["holdout_sha256_expected"] != args.holdout_sha256:
        raise PgpSubStop("The config or the holdout hash differs from the scorer manifest.")
    for key, path in (("script_sha256", __file__), ("data_script_sha256", SCRIPT_DIR / "pgpsub_data.py"),
                      ("arms_script_sha256", SCRIPT_DIR / "tdi_arms.py")):
        if td.sha256_file(path) != manifest[key]:
            raise PgpSubStop(f"{key} differs from the scorer manifest.")
    out_dir = tr.new_output_dir(args.out_dir)
    members = sr.select_members(args, cfg, tp)
    holdout = read_holdout_unlabeled(args.holdout_file, args.holdout_sha256)
    started = time.time()
    result = score_core(manifest, mdir, members, holdout,
                        lambda m, o: sr.embed_member(ops, builder, m, args, o, tp), out_dir)
    record = dict(result, decision="D072", mode="score_holdout", combination_rule=COMBINATION_RULE,
                  input_sha256={"scorer_manifest": args.scorer_manifest_sha256, "holdout": args.holdout_sha256,
                                "config": args.config_sha256},
                  script_sha256=td.sha256_file(__file__), holdout_labels_loaded=False,
                  hostname=socket.gethostname(), seconds=time.time() - started,
                  output_sha256={n: td.sha256_file(out_dir / n)
                                 for n in ("pgpsub_holdout_member_scores.csv", "pgpsub_holdout_scores.csv")})
    td.write_json_exclusive(out_dir / "pgpsub_holdout_score_summary.json", record)
    return record


def holdout_metrics(scores, labels, cutoff) -> dict:
    s, y = np.asarray(scores, dtype=float), np.asarray(labels, dtype=int)
    flag = s >= cutoff
    tp, fp = int((flag & (y == 1)).sum()), int((flag & (y == 0)).sum())
    n_pos, n_neg = int(y.sum()), int((y == 0).sum())
    out = {"n": len(y), "n_pos": n_pos, "prevalence": n_pos / len(y), "n_flagged": tp + fp, "tp": tp, "fp": fp,
           "fn": n_pos - tp, "tn": n_neg - fp,
           "precision": tp / (tp + fp) if tp + fp else None,
           "recall": tp / n_pos if n_pos else None, "false_positive_rate": fp / n_neg if n_neg else None}
    for pi in ASSUMED_PREVALENCES:
        r, f = out["recall"], out["false_positive_rate"]
        den = None if r is None or f is None else r * pi + f * (1 - pi)
        out[f"adj_precision_prev_{pi:g}"] = (r * pi / den) if den else None
    out.update({k: v for k, v in td.binary_metrics(y, s).items() if k in ("auprc", "auroc")})
    return out


def group_bootstrap(groups, scores, labels, cutoff, n_boot, seed) -> dict:
    """Percentile 95 percent interval over resampled scaffold groups (whole groups, with replacement)."""
    g = np.asarray(groups)
    index = {k: np.flatnonzero(g == k) for k in sorted(set(g.tolist()))}
    keys = list(index)
    rng = np.random.default_rng(seed)
    draws = {k: [] for k in ("n_flagged", "precision", "recall", "false_positive_rate")}
    for _ in range(n_boot):
        pick = np.concatenate([index[keys[i]] for i in rng.integers(0, len(keys), len(keys))])
        m = holdout_metrics(np.asarray(scores)[pick], np.asarray(labels)[pick], cutoff)
        for k in draws:
            draws[k].append(m[k])
    out = {"n_bootstrap": n_boot, "seed": seed, "n_groups": len(keys), "unit": "scaffold group"}
    for k, v in draws.items():
        defined = [x for x in v if x is not None]
        out[k] = {"n_undefined": len(v) - len(defined),
                  "lo": float(np.percentile(defined, 2.5)) if defined else None,
                  "hi": float(np.percentile(defined, 97.5)) if defined else None}
    return out


def run_evaluate(args) -> dict:
    """Join the pinned holdout labels to the frozen scores once and report. Applies no pass/fail rule."""
    if args.authorize_holdout_labels is not True:
        raise PgpSubStop("Reading the holdout labels needs --authorize-holdout-labels.")
    sdir = Path(args.scores_dir)
    for name, want in (("pgpsub_holdout_scores.csv", args.scores_sha256),
                       ("pgpsub_holdout_score_summary.json", args.summary_sha256)):
        if td.sha256_file(sdir / name) != want:
            raise PgpSubStop(f"{name} does not match the supplied sha256.")
    summary = json.loads((sdir / "pgpsub_holdout_score_summary.json").read_text())
    if summary.get("holdout_labels_loaded") is not False or summary["input_sha256"]["holdout"] != args.holdout_sha256:
        raise PgpSubStop("The score summary does not match the pinned holdout or records label access.")
    if td.sha256_file(args.holdout_file) != args.holdout_sha256:
        raise PgpSubStop("The holdout file does not match the pinned sha256.")
    labels = {s["ik"]: s["labels"][pd.ENDPOINT] for s in pd.read_structures(args.holdout_file)}
    rows = td.read_csv_rows(sdir / "pgpsub_holdout_scores.csv")
    if {r["ik"] for r in rows} != set(labels) or len(rows) != len(labels):
        raise PgpSubStop("The scored structures are not exactly the holdout structures.")
    cutoff = float(summary["cutoff"])
    scores = [float(r["score"]) for r in rows]
    y = [labels[r["ik"]] for r in rows]
    if [int(r["flagged"]) for r in rows] != [int(s >= cutoff) for s in scores]:
        raise PgpSubStop("Stored flags disagree with the stored scores and cutoff.")
    out_dir = tr.new_output_dir(args.out_dir)
    td.write_csv_exclusive(out_dir / "pgpsub_holdout_joined.csv", EVAL_COLUMNS,
                           [{**{k: r[k] for k in EVAL_COLUMNS if k != "label"}, "label": l} for r, l in zip(rows, y)])
    record = {"decision": "D072", "mode": "evaluate", "cutoff": summary["cutoff"],
              "metrics": holdout_metrics(scores, y, cutoff),
              "bootstrap": group_bootstrap([r["group"] for r in rows], scores, y, cutoff, args.n_bootstrap,
                                           args.bootstrap_seed),
              "pass_fail": None, "pass_fail_note": "No holdout pass criterion has been set; none is applied.",
              "input_sha256": {"scores": args.scores_sha256, "score_summary": args.summary_sha256,
                               "holdout": args.holdout_sha256},
              "script_sha256": td.sha256_file(__file__), "bias_note": "One scoring of the sealed holdout; the model and cutoff were fixed before it."}
    td.write_json_exclusive(out_dir / "pgpsub_holdout_evaluation.json", record)
    return record


# ---------------------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    split = sub.add_parser("split", help="hygiene, reconciliation, split, support and overlap checks; no model")
    for name in ("config", "config-sha256", "esposito-dir", "repo-root", "panel-csv", "candidate-csv", "out-dir"):
        split.add_argument(f"--{name}", required=True)

    def model_args(p):
        for name in ("config", "config-sha256", "pgpsub-split-dir", "structures-dev-sha256", "folds-sha256",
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

    gate = sub.add_parser("gate", help="frozen encoder reference gate and embedding of one cell; no fitting")
    model_args(gate)
    gate.add_argument("--cell", required=True, type=int)

    race = sub.add_parser("race", help="four-arm race on the development matrix only")
    model_args(race)
    race.add_argument("--timing-only-cell", type=int, default=None)
    race.add_argument("--smoke-cell", type=int, default=None)
    race.add_argument("--requested-wall-seconds", type=float, default=None)
    fit = sub.add_parser("fit-heads", help="refit the 75 arm C heads on development data only, verify they reproduce the race predictions, save them")
    model_args(fit)
    for name in ("race-dir", "race-summary-sha256", "race-predictions-sha256", "tradeoff-dir", "tradeoff-table-sha256",
                 "holdout-sha256"):
        fit.add_argument(f"--{name}", required=True)
    fit.add_argument("--precision-floor", required=True, type=float)
    fit.add_argument("--min-flagged", required=True, type=int)
    fit.add_argument("--repro-tolerance", required=True, type=float)

    score = sub.add_parser("score-holdout", help="score the sealed holdout with the saved heads; labels are not read")
    for name in ("config", "config-sha256", "run-root", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "out-dir", "dataset", "dataset-sha256", "original-split",
                 "original-split-sha256", "reference-dir", "scorer-manifest-dir", "scorer-manifest-sha256",
                 "holdout-file", "holdout-sha256"):
        score.add_argument(f"--{name}", required=True)
    score.add_argument("--trial-index", required=True, type=int)
    score.add_argument("--reference-tolerance", required=True, type=float)
    score.add_argument("--batch-size", required=True, type=int)
    score.add_argument("--torch-threads", required=True, type=int)
    score.add_argument("--lgbm-threads", required=True, type=int)
    score.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    score.add_argument("--authorize-inference", action="store_true")
    score.add_argument("--authorize-holdout-scoring", action="store_true")

    evaluate = sub.add_parser("evaluate", help="join the holdout labels to the frozen scores once; no pass/fail rule")
    for name in ("scores-dir", "scores-sha256", "summary-sha256", "holdout-file", "holdout-sha256", "out-dir"):
        evaluate.add_argument(f"--{name}", required=True)
    evaluate.add_argument("--n-bootstrap", required=True, type=int)
    evaluate.add_argument("--bootstrap-seed", required=True, type=int)
    evaluate.add_argument("--authorize-holdout-labels", action="store_true")

    tradeoff = sub.add_parser("tradeoff", help="development tradeoff table from the race's out-of-fold predictions; no model")
    for name in ("race-dir", "summary-sha256", "predictions-sha256", "out-dir"):
        tradeoff.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)

    if args.mode in ("fit-heads", "score-holdout", "evaluate"):
        runner = {"fit-heads": run_fit_heads, "score-holdout": run_score_holdout, "evaluate": run_evaluate}[args.mode]
        result = runner(args)
        print(json.dumps({k: v for k, v in result.items() if k not in ("members", "gates")}, default=str))
        return 0
    if args.mode == "tradeoff":
        print(json.dumps(run_tradeoff(args), default=str))
        return 0
    if args.mode == "split":
        report = run_split(args)
        print(json.dumps({"by_part": report["by_part"], "fold_support": report["fold_support"],
                          "overlap_decision_required_for": report["overlap"]["decision_required_for"],
                          "output_sha256": report["output_sha256"]}, default=str))
        return EXIT_DECISION_REQUIRED if report["overlap"]["decision_required"] else 0
    if args.mode == "gate":
        print(json.dumps(run_gate(args), default=str))
        return 0
    result = run_race(args)
    print(json.dumps({"selection": result.get("selection"), "fine_tune_trigger": result.get("fine_tune_trigger")}
                     if "selection" in result else result, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
