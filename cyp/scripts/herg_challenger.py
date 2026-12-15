"""hERG arm C LightGBM challenger: nested scaffold-grouped development study (Tripwire-hERG-001).

Dev evidence only. Arm C, its configuration and its frozen cutoff are not touched; nothing here selects a winner or freezes
anything. The sealed holdout and the external sets are never read.

Subcommands
  test       D070: the frozen rung 3 head scores the sealed partitions once as a 75-member ensemble (separately authorized);
             `--timing-only-cell N` is a dev-only rehearsal that opens no sealed file.
  run        Frozen-encoder inference (the `sub_run` machinery, unchanged) for the 75 development members, then, per
             member, a three-rung capacity ladder of LightGBM heads on the 600-dimensional embedding. Per member and
             rung: four inner fits (train on three of the four outer-training folds, validate on the fourth; the
             existing folds are the inner folds, nothing is re-split) and one outer refit on the whole outer training
             pool. Every fit logs train (and, for inner fits, inner-validation) AUPRC and log loss at every boosting
             round. The embeddings are saved for reuse. `--timing-only-cell N` runs one member and writes only a timing
             record and the rung-1 reproduction check.
  summarize  No model, no encoder. Reads the run directory and the saved race predictions, picks a rung per member
             from inner scores only, and evaluates the approved win rule (comparisons A and B), the ladder curves and the
             subgroup counts.

Ladder, selection, win rule and every constant live in the frozen challenger config, whose SHA-256 is required on the
command line. Every output goes into a new directory (`run --resume` may continue a run directory that this script
created). Outer-fold labels are used only to evaluate; they never enter a rung choice or a cutoff.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import herg_data as hd  # noqa: E402
import herg_run as hr  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

ChallengerStop = sr.SubStop
CURVE_METRICS = ("binary_logloss", "average_precision")
CURVE_COLUMNS = ("cell_index", "rung", "fit", "round", "train_logloss", "train_auprc", "valid_logloss", "valid_auprc")
LADDER_KEYS = ("num_leaves", "max_depth", "min_child_samples")
NOTE = ("Development evidence, not independent validation. LightGBM's logged average_precision is its own metric and "
        "can differ slightly from scikit-learn's AUPRC, which is used for rung selection and for every reported AUPRC.")


# ------------------------------------------------------------------------------------------------ config
def load_challenger_config(path, expected_sha256: str, base_cfg: dict) -> dict:
    """Verify the hash and the structure; the fixed LightGBM settings and rung 1 must equal the base arm C exactly."""
    sr.verify_hash("challenger config", path, expected_sha256)
    cfg = td.read_json(path)
    for key in ("fixed", "rungs", "inner", "selection", "win_rule", "reference_C", "subgroups", "reproduction"):
        if key not in cfg:
            raise ChallengerStop(f"The challenger config is missing '{key}'.")
    c_params = dict(base_cfg["arms"]["C"]["params"])
    fixed = cfg["fixed"]
    if set(fixed) | set(LADDER_KEYS) != set(c_params):
        raise ChallengerStop("Fixed settings plus the ladder keys must cover exactly the arm C parameters.")
    for key, value in fixed.items():
        if c_params[key] != value:
            raise ChallengerStop(f"Fixed setting {key} differs from arm C: {value!r} versus {c_params[key]!r}.")
    rungs = cfg["rungs"]
    if [r["rung"] for r in rungs] != list(range(1, len(rungs) + 1)) or len(rungs) < 2:
        raise ChallengerStop("Rungs must be numbered 1..n in order, with at least two.")
    for r in rungs:
        if set(r) != {"rung", *LADDER_KEYS}:
            raise ChallengerStop(f"Rung {r.get('rung')} must carry exactly {LADDER_KEYS}.")
    for key in LADDER_KEYS:
        if rungs[0][key] != c_params[key]:
            raise ChallengerStop(f"Rung 1 must equal the current arm C: {key} {rungs[0][key]!r} versus {c_params[key]!r}.")
    if cfg["inner"].get("n_inner_folds") != 4:
        raise ChallengerStop("The approved design uses the four other outer-training folds as inner folds.")
    wr = cfg["win_rule"]
    for key in ("target_fpr", "min_recall_gain", "max_fpr_excess", "min_positive_repetitions", "auprc_tolerance",
                "bootstrap_replicates", "bootstrap_seed", "interval"):
        if key not in wr:
            raise ChallengerStop(f"win_rule is missing '{key}'.")
    if not 0 < wr["target_fpr"] < 1:
        raise ChallengerStop("target_fpr must lie in (0, 1).")
    return cfg


def lgbm_params(ch: dict, rung: int) -> dict:
    """The arm C parameter dictionary with this rung's three ladder settings; validated by the frozen arm validator."""
    spec_rung = next((r for r in ch["rungs"] if r["rung"] == rung), None)
    if spec_rung is None:
        raise ChallengerStop(f"Unknown rung {rung}.")
    params = dict(ch["fixed"])
    params.update({k: spec_rung[k] for k in LADDER_KEYS})
    ta.validate_spec({"kind": "lgbm_embedding", "params": params})
    return params


# ------------------------------------------------------------------------------------------------ pure helpers
def inner_fold_ids(assignment: dict, outer_fold: int) -> list:
    ids = sorted(set(assignment.values()) - {outer_fold})
    if len(ids) != 4:
        raise ChallengerStop(f"Expected four inner folds besides outer fold {outer_fold}; found {ids}.")
    return ids


def fit_with_curves(params: dict, x_fit, y_fit, x_val, y_val, seed: int, n_jobs: int) -> dict:
    """The arm C fit (same estimator, same seed, float64 inputs) with train and optional validation curves.

    The evaluation sets only record metrics; they do not change the model. Returns {"predict", "curves"} where curves maps
    (set name, metric) to an array with one value per boosting round."""
    ta.validate_spec({"kind": "lgbm_embedding", "params": params})
    if n_jobs is None or int(n_jobs) < 1:
        raise ChallengerStop("LightGBM needs an explicit positive thread count.")
    x = np.asarray(x_fit, dtype=np.float64)
    y = np.asarray(y_fit, dtype=int)
    if len(np.unique(y)) < 2:
        raise ChallengerStop("Training labels must contain both classes.")
    if not np.isfinite(x).all():
        raise ChallengerStop("Non-finite features.")
    sets, names = [(x, y)], ["train"]
    if x_val is not None:
        xv, yv = np.asarray(x_val, dtype=np.float64), np.asarray(y_val, dtype=int)
        if len(np.unique(yv)) < 2:
            raise ChallengerStop("Inner-validation labels must contain both classes.")
        sets.append((xv, yv))
        names.append("valid")
    import lightgbm as lgb

    model = lgb.LGBMClassifier(**params, random_state=int(seed), n_jobs=int(n_jobs), verbose=-1)
    model.fit(x, y, eval_set=sets, eval_names=names, eval_metric=list(CURVE_METRICS))
    n_rounds = int(params["n_estimators"])
    curves = {}
    for name in names:
        for metric in CURVE_METRICS:
            values = np.asarray(model.evals_result_[name][metric], dtype=np.float64)
            if len(values) != n_rounds:
                raise ChallengerStop(f"Curve {name}/{metric} has {len(values)} values, expected {n_rounds}.")
            curves[(name, metric)] = values

    def predict(features):
        f = np.asarray(features, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != x.shape[1]:
            raise ChallengerStop(f"Feature shape {f.shape} does not match the fitted head ({x.shape[1]}).")
        return model.predict_proba(f)[:, 1].astype(np.float64)

    return {"predict": predict, "curves": curves}


def curve_rows(cell_index: int, rung: int, fit_label: str, curves: dict) -> list:
    n = len(curves[("train", CURVE_METRICS[0])])
    rows = []
    for i in range(n):
        row = {"cell_index": cell_index, "rung": rung, "fit": fit_label, "round": i + 1,
               "train_logloss": repr(float(curves[("train", "binary_logloss")][i])),
               "train_auprc": repr(float(curves[("train", "average_precision")][i])),
               "valid_logloss": "", "valid_auprc": ""}
        if ("valid", "binary_logloss") in curves:
            row["valid_logloss"] = repr(float(curves[("valid", "binary_logloss")][i]))
            row["valid_auprc"] = repr(float(curves[("valid", "average_precision")][i]))
        rows.append(row)
    return rows


def cutoff_at_fpr(scores, labels, target_fpr: float) -> float:
    """The lowest cutoff at which `score > cutoff` flags at most floor(target * n_negatives) negatives. Chosen from the
    scores and labels given (inner scores for the cutoff used on an outer fold). Ties at the boundary are not flagged."""
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    neg = np.sort(s[y == 0])[::-1]
    if len(neg) == 0:
        raise ChallengerStop("No negatives to set a false-positive rate on.")
    allowed = int(math.floor(target_fpr * len(neg) + 1e-9))
    if allowed >= len(neg):
        return float("-inf")
    return float(neg[allowed])


def call_rates(scores, labels, cutoff: float) -> dict:
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    flag = s > cutoff
    pos, neg = int((y == 1).sum()), int((y == 0).sum())
    tp, fp = int((flag & (y == 1)).sum()), int((flag & (y == 0)).sum())
    return {"n_flagged": int(flag.sum()), "tp": tp, "fp": fp, "recall": (tp / pos) if pos else None,
            "fpr": (fp / neg) if neg else None}


def select_rung(inner_auprc: dict) -> int:
    """Highest inner pooled AUPRC; an exact tie goes to the lower rung."""
    if not inner_auprc or any(v is None for v in inner_auprc.values()):
        raise ChallengerStop("Every rung needs a defined inner pooled AUPRC.")
    return max(sorted(inner_auprc), key=lambda r: (inner_auprc[r], -r))


def read_saved_c(path) -> dict:
    """cell_index -> {ik: p} for arm C from the race validation predictions."""
    out = {}
    for row in td.read_csv_rows(path):
        if row["arm"] != "C":
            continue
        out.setdefault(int(row["cell_index"]), {})[row["ik"]] = float(row["p"])
    return out


def reproduction_diff(ik_val, rung1_pred, saved_for_cell: dict) -> float:
    if set(ik_val) != set(saved_for_cell):
        raise ChallengerStop("The saved arm C predictions cover different structures than the member's validation fold.")
    return float(max(abs(p - saved_for_cell[ik]) for ik, p in zip(ik_val, rung1_pred)))


# ------------------------------------------------------------------------------------------------ one member
def fit_ladder(ch, member, train, val, lookup, assignment, n_jobs, timing=None) -> dict:
    """All rungs for one member. Returns arrays, curve rows and per-rung timing."""
    seed = member["seed"]
    y_train = np.array([s["labels"][hd.ENDPOINT] for s in train], dtype=int)
    y_val = np.array([s["labels"][hd.ENDPOINT] for s in val], dtype=int)
    x_train = np.asarray(lookup([s["SMILES"] for s in train]), dtype=np.float64)
    x_val = np.asarray(lookup([s["SMILES"] for s in val]), dtype=np.float64)
    pool_fold = np.array([assignment[s["compound_id"]] for s in train], dtype=int)
    inner_ids = inner_fold_ids(assignment, member["fold"])
    if set(np.unique(pool_fold)) != set(inner_ids):
        raise ChallengerStop("The outer training pool does not consist of exactly the four inner folds.")
    n_rungs = len(ch["rungs"])
    inner = np.full((n_rungs, len(train)), np.nan)
    outer = np.full((n_rungs, len(val)), np.nan)
    rows, seconds = [], {}
    for r in ch["rungs"]:
        rung, params = r["rung"], lgbm_params(ch, r["rung"])
        t0 = time.time()
        for k in inner_ids:
            fit_idx, val_idx = np.where(pool_fold != k)[0], np.where(pool_fold == k)[0]
            f = fit_with_curves(params, x_train[fit_idx], y_train[fit_idx], x_train[val_idx], y_train[val_idx], seed, n_jobs)
            inner[rung - 1, val_idx] = f["predict"](x_train[val_idx])
            rows += curve_rows(member["cell_index"], rung, f"inner{k}", f["curves"])
        t1 = time.time()
        f = fit_with_curves(params, x_train, y_train, None, None, seed, n_jobs)
        outer[rung - 1] = f["predict"](x_val)
        rows += curve_rows(member["cell_index"], rung, "outer", f["curves"])
        seconds[rung] = {"inner_seconds": t1 - t0, "outer_seconds": time.time() - t1}
    if np.isnan(inner).any() or np.isnan(outer).any():
        raise ChallengerStop("Missing predictions after the ladder.")
    inner_auprc = {rung: td.binary_metrics(y_train, inner[rung - 1])["auprc"] for rung in range(1, n_rungs + 1)}
    return {"y_train": y_train, "y_val": y_val, "inner": inner, "outer": outer, "curve_rows": rows,
            "seconds": seconds, "inner_auprc": inner_auprc, "selected_rung": select_rung(inner_auprc),
            "ik_train": [s["ik"] for s in train], "ik_val": [s["ik"] for s in val]}


def write_member(out_dir: Path, member, emb, res, repro_diff, sha_of_embedding, timing) -> None:
    mdir = out_dir / "members" / f"cell_{member['cell_index']:03d}"
    mdir.mkdir(parents=True, exist_ok=False)
    np.savez(mdir / "arrays.npz", ik_train=np.array(res["ik_train"]), y_train=res["y_train"], inner=res["inner"],
             ik_val=np.array(res["ik_val"]), y_val=res["y_val"], outer=res["outer"])
    td.write_csv_exclusive(mdir / "curves.csv", CURVE_COLUMNS, res["curve_rows"])
    info = {"member": member, "gate": emb["gate"], "state_sha256": emb["state_sha256"], "timing": timing,
            "rung_seconds": {str(k): v for k, v in res["seconds"].items()},
            "inner_auprc": {str(k): v for k, v in res["inner_auprc"].items()},
            "selected_rung": res["selected_rung"], "rung1_vs_saved_C_max_abs_diff": repro_diff,
            "arrays_sha256": td.sha256_file(mdir / "arrays.npz"), "curves_sha256": td.sha256_file(mdir / "curves.csv"),
            "embedding_sha256": sha_of_embedding}
    td.write_json_exclusive(mdir / "member.json", info)
    with open(mdir / "DONE", "x") as handle:
        handle.write("done\n")


def run_one(ops, builder, member, args, base_cfg, ch, tp, dev, folds, saved_c):
    ordered = sorted({s["SMILES"] for s in dev})
    emb = sr.embed_member(ops, builder, member, args, ordered, tp)
    lookup = sr.make_lookup(ordered, emb["matrix"])
    train, val = sr.split_by_fold(dev, folds, member)
    t3 = time.time()
    res = fit_ladder(ch, member, train, val, lookup, folds[member["repetition"]], args.lgbm_threads)
    emb["timing"]["head_seconds"] = time.time() - t3
    emb["timing"]["member_seconds"] = time.time() - emb["t0"]
    saved = saved_c.get(member["cell_index"])
    if saved is None:
        raise ChallengerStop(f"No saved arm C predictions for cell {member['cell_index']}.")
    diff = reproduction_diff(res["ik_val"], res["outer"][0], saved)
    return emb, res, diff


# ------------------------------------------------------------------------------------------------ run mode
def run_run(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise ChallengerStop("The challenger run on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    base = hr.load_config(args.config, args.config_sha256)
    ch = load_challenger_config(args.challenger_config, args.challenger_config_sha256, base)
    dev, folds, hashes = hr.load_dev(args, base)
    hashes["challenger_config"] = args.challenger_config_sha256
    hashes["race_predictions"] = sr.verify_hash("race predictions", args.race_predictions, args.race_predictions_sha256)
    saved_c = read_saved_c(args.race_predictions)
    members = sorted(sr.select_members(args, base, tp), key=lambda m: m["cell_index"])
    ops = tp.load_ops() if ops is None else ops
    import lightgbm

    timing_only = args.timing_only_cell is not None
    if timing_only:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise ChallengerStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    out_dir = None if timing_only else Path(args.out_dir)
    state = {"hashes": hashes, "script_sha256": td.sha256_file(__file__), "lightgbm_version": lightgbm.__version__,
             "lgbm_threads": args.lgbm_threads, "torch_threads": args.torch_threads, "batch_size": args.batch_size,
             "reference_tolerance": args.reference_tolerance, "accelerator": args.accelerator}
    if timing_only:
        out = tr.new_output_dir(args.out_dir)
    elif args.resume and out_dir.exists():
        previous = td.read_json(out_dir / "run_state.json")
        if previous["hashes"] != hashes or previous["script_sha256"] != state["script_sha256"]:
            raise ChallengerStop("Resume refused: inputs or the script differ from the run that created this directory.")
        out = out_dir
    else:
        out = tr.new_output_dir(args.out_dir)
        (out / "members").mkdir()
        (out / "embeddings").mkdir()
        td.write_json_exclusive(out / "run_state.json", state)
    started, results = time.time(), []
    ordered_all = sorted({s["SMILES"] for s in dev})
    if not timing_only and not (out / "smiles_order.txt").exists():
        with open(out / "smiles_order.txt", "x") as handle:
            handle.write("\n".join(ordered_all) + "\n")
    for member in members:
        if not timing_only and (out / "members" / f"cell_{member['cell_index']:03d}" / "DONE").exists():
            continue
        if not timing_only and (out / "members" / f"cell_{member['cell_index']:03d}").exists():
            raise ChallengerStop(f"Cell {member['cell_index']} has an unfinished directory; remove it before resuming.")
        emb, res, diff = run_one(ops, builder, member, args, base, ch, tp, dev, folds, saved_c)
        if diff > ch["reproduction"]["tolerance"] and not timing_only:
            raise ChallengerStop(f"Cell {member['cell_index']}: rung 1 differs from the saved arm C by {diff:.3e}, above "
                                 f"{ch['reproduction']['tolerance']}; stopped.")
        emb_sha = None
        if not timing_only:
            path = out / "embeddings" / f"emb_cell_{member['cell_index']:03d}.npy"
            with open(path, "xb") as handle:
                np.save(handle, np.asarray(emb["matrix"]))
            emb_sha = td.sha256_file(path)
            write_member(out, member, emb, res, diff, emb_sha, emb["timing"])
        if timing_only:
            results.append((member, emb, res, diff))
        print(f"cell {member['cell_index']}: member {emb['timing']['member_seconds']:.1f} s, rung-1 reproduction "
              f"max |diff| {diff:.2e}, selected rung {res['selected_rung']}", flush=True)
    if timing_only:
        member, emb, res, diff = results[0]
        n = base["members"]["n_members"]
        record = {
            "mode": "challenger_timing_only", "cell_index": member["cell_index"], "timing": emb["timing"],
            "rung_seconds": {str(k): v for k, v in res["seconds"].items()},
            "per_member_seconds": emb["timing"]["member_seconds"], "n_members": n,
            "extrapolated_total_seconds": emb["timing"]["member_seconds"] * n,
            "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
            "requested_wall_seconds": args.requested_wall_seconds, "gate": emb["gate"],
            "state_sha256": emb["state_sha256"], "rung1_vs_saved_C_max_abs_diff": diff,
            "reproduction_tolerance": ch["reproduction"]["tolerance"],
            "reproduces_saved_C": bool(diff <= ch["reproduction"]["tolerance"]),
            "inner_auprc": {str(k): v for k, v in res["inner_auprc"].items()}, "selected_rung": res["selected_rung"],
            "n_fits": len(ch["rungs"]) * 5, "total_seconds_including_setup": time.time() - started,
            "hostname": socket.gethostname(), "sealed_file_loaded": False, "note": NOTE, **state,
        }
        if args.requested_wall_seconds is not None:
            record["extrapolated_fraction_of_requested_wall"] = record["extrapolated_total_seconds"] / args.requested_wall_seconds
            record["fits_requested_wall"] = bool(record["extrapolated_total_seconds"] < args.requested_wall_seconds)
        td.write_json_exclusive(out / f"challenger_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    done = sorted(p.parent.name for p in (out / "members").glob("cell_*/DONE"))
    manifest = {"mode": "challenger_run", "n_members_done": len(done), "n_members_expected": len(members),
                "members_done": done, "seconds_this_invocation": time.time() - started,
                "hostname": socket.gethostname(), "sealed_file_loaded": False, "note": NOTE, **state}
    td.write_json_exclusive(out / f"run_manifest_{int(time.time())}.json", manifest)
    return manifest


# ------------------------------------------------------------------------------------------------ summarize
def load_member_dir(mdir: Path) -> dict:
    info = td.read_json(mdir / "member.json")
    if td.sha256_file(mdir / "arrays.npz") != info["arrays_sha256"]:
        raise ChallengerStop(f"{mdir.name}: arrays.npz hash differs from member.json.")
    if td.sha256_file(mdir / "curves.csv") != info["curves_sha256"]:
        raise ChallengerStop(f"{mdir.name}: curves.csv hash differs from member.json.")
    z = np.load(mdir / "arrays.npz", allow_pickle=False)
    return {"info": info, "member": info["member"], "ik_train": list(z["ik_train"]), "y_train": z["y_train"],
            "inner": z["inner"], "ik_val": list(z["ik_val"]), "y_val": z["y_val"], "outer": z["outer"]}


def paired_bootstrap(blocker_idx, flags_a, flags_b, groups, n_structures, replicates, seed, interval) -> dict:
    """Bootstrap over scaffold groups of mean_m [recall_a(m) - recall_b(m)].

    blocker_idx[m]: global structure indices of member m's validation blockers; flags_a[m], flags_b[m]: 0/1 flags on
    them; groups: scaffold-group code of every global structure. One resample of groups is applied to every member."""
    g = np.asarray(groups, dtype=int)
    n_groups = int(g.max()) + 1
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n_groups, np.full(n_groups, 1.0 / n_groups), size=replicates).astype(np.float64)
    w = counts[:, g]                                             # replicates x structures
    diffs = np.zeros((replicates, len(blocker_idx)))
    valid = np.ones((replicates, len(blocker_idx)), dtype=bool)
    for m, idx in enumerate(blocker_idx):
        wm = w[:, idx]
        den = wm.sum(axis=1)
        ok = den > 0
        ra = np.where(ok, (wm @ np.asarray(flags_a[m], dtype=float)) / np.where(ok, den, 1), np.nan)
        rb = np.where(ok, (wm @ np.asarray(flags_b[m], dtype=float)) / np.where(ok, den, 1), np.nan)
        diffs[:, m] = ra - rb
    stat = np.nanmean(diffs, axis=1)
    lo, hi = (1 - interval) / 2, 1 - (1 - interval) / 2
    return {"replicates": replicates, "interval": interval, "low": float(np.quantile(stat, lo)),
            "high": float(np.quantile(stat, hi)), "bootstrap_mean": float(np.mean(stat))}


def ladder_comparison_a(members_data, ch, groups_of, rung_of_member, target_fpr) -> dict:
    """Comparison A for one challenger definition: per member cutoffs from inner scores (own scores only), applied to the
    outer fold. rung_of_member maps cell index to the rung used by this challenger."""
    per_member, blocker_idx, flags_ch, flags_r1 = [], [], [], []
    for d in members_data:
        cell, y_tr, y_val = d["member"]["cell_index"], d["y_train"], d["y_val"]
        out = {"cell_index": cell, "repetition": d["member"]["repetition"], "fold": d["member"]["fold"],
               "rung": rung_of_member[cell]}
        calls = {}
        for label, rung in (("challenger", rung_of_member[cell]), ("rung1", 1)):
            cut = cutoff_at_fpr(d["inner"][rung - 1], y_tr, target_fpr)
            flag = d["outer"][rung - 1] > cut
            rates = call_rates(d["outer"][rung - 1], y_val, cut)
            out[f"{label}_cutoff"], out[f"{label}_recall"], out[f"{label}_fpr"] = cut, rates["recall"], rates["fpr"]
            calls[label] = flag
        per_member.append(out)
        pos = np.where(y_val == 1)[0]
        blocker_idx.append(np.array([groups_of["index"][d["ik_val"][i]] for i in pos], dtype=int))
        flags_ch.append(calls["challenger"][pos].astype(int))
        flags_r1.append(calls["rung1"][pos].astype(int))
    return {"per_member": per_member, "blocker_idx": blocker_idx, "flags_challenger": flags_ch, "flags_rung1": flags_r1}


def summarize_comparison_a(comp, groups, n_structures, wr) -> dict:
    rows = comp["per_member"]
    gains = np.array([r["challenger_recall"] - r["rung1_recall"] for r in rows])
    fpr_gain = np.array([r["challenger_fpr"] - r["rung1_fpr"] for r in rows])
    by_rep = {}
    for r, gval in zip(rows, gains):
        by_rep.setdefault(r["repetition"], []).append(gval)
    rep_means = {int(k): float(np.mean(v)) for k, v in sorted(by_rep.items())}
    ci = paired_bootstrap(comp["blocker_idx"], comp["flags_challenger"], comp["flags_rung1"], groups, n_structures,
                          wr["bootstrap_replicates"], wr["bootstrap_seed"], wr["interval"])
    return {"n_members": len(rows), "mean_challenger_recall": float(np.mean([r["challenger_recall"] for r in rows])),
            "mean_rung1_recall": float(np.mean([r["rung1_recall"] for r in rows])),
            "mean_recall_gain": float(gains.mean()), "bootstrap": ci,
            "mean_challenger_fpr": float(np.mean([r["challenger_fpr"] for r in rows])),
            "mean_rung1_fpr": float(np.mean([r["rung1_fpr"] for r in rows])),
            "mean_fpr_excess": float(fpr_gain.mean()), "repetition_mean_gains": rep_means,
            "n_positive_repetitions": int(sum(1 for v in rep_means.values() if v > 0)),
            "n_members_changed": int(sum(1 for r in rows if r["rung"] != 1))}


def pooled_scores(members_data, rung_of_member, ik_index, n_structures) -> np.ndarray:
    """Mean over the members that held each structure out, using the given rung per member."""
    total, count = np.zeros(n_structures), np.zeros(n_structures)
    for d in members_data:
        rung = rung_of_member[d["member"]["cell_index"]]
        for ik, p in zip(d["ik_val"], d["outer"][rung - 1]):
            total[ik_index[ik]] += p
            count[ik_index[ik]] += 1
    if (count == 0).any():
        raise ChallengerStop("Some development structures were never held out.")
    return total / count


def pooled_from_saved(saved_c: dict, ik_index, n_structures) -> np.ndarray:
    total, count = np.zeros(n_structures), np.zeros(n_structures)
    for cell, d in saved_c.items():
        for ik, p in d.items():
            total[ik_index[ik]] += p
            count[ik_index[ik]] += 1
    if (count == 0).any():
        raise ChallengerStop("Some structures lack saved arm C predictions.")
    return total / count


def pooled_operating_point(scores, labels, target_fpr) -> dict:
    cut = cutoff_at_fpr(scores, labels, target_fpr)
    out = call_rates(scores, labels, cut)
    out["cutoff"] = cut
    out["auprc"] = td.binary_metrics(labels, scores)["auprc"]
    return out


def evaluate_win_rule(wr: dict, a: dict, b_gain: float, auprc_challenger: float, auprc_c: float) -> dict:
    """The approved rule, every condition reported."""
    conditions = {
        "recall_gain_at_least_minimum_and_interval_excludes_zero":
            bool(a["mean_recall_gain"] >= wr["min_recall_gain"] and a["bootstrap"]["low"] > 0),
        "fpr_excess_within_limit": bool(a["mean_fpr_excess"] <= wr["max_fpr_excess"]),
        "positive_in_enough_repetitions": bool(a["n_positive_repetitions"] >= wr["min_positive_repetitions"]),
        "comparison_b_same_sign_and_gain_at_least_minimum": bool(b_gain >= wr["min_recall_gain"]),
        "pooled_auprc_within_tolerance_of_C": bool(auprc_challenger - auprc_c >= wr["auprc_tolerance"]),
    }
    return {"conditions": conditions, "challenger_wins": bool(all(conditions.values())),
            "values": {"mean_recall_gain": a["mean_recall_gain"], "interval_low": a["bootstrap"]["low"],
                       "mean_fpr_excess": a["mean_fpr_excess"], "n_positive_repetitions": a["n_positive_repetitions"],
                       "comparison_b_recall_gain": b_gain, "auprc_difference_vs_C": auprc_challenger - auprc_c}}


def subgroup_counts(flags_by_model: dict, labels, mask) -> dict:
    """Blockers in the subgroup, and how many each model misses at its comparison-B operating point."""
    y = np.asarray(labels, dtype=int)
    sel = (y == 1) & np.asarray(mask, dtype=bool)
    out = {"blockers": int(sel.sum())}
    for name, flag in flags_by_model.items():
        miss = int((~flag[sel]).sum())
        out[name] = {"misses": miss, "miss_rate": (miss / int(sel.sum())) if sel.sum() else None}
    return out


def basic_amine_flags(smiles_list, smarts: str) -> np.ndarray:
    from rdkit import Chem

    patt = Chem.MolFromSmarts(smarts)
    if patt is None:
        raise ChallengerStop("The basic-amine SMARTS does not parse.")
    out = []
    for s in smiles_list:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            raise ChallengerStop(f"Unparseable SMILES {s!r}.")
        out.append(mol.HasSubstructMatch(patt))
    return np.array(out, dtype=bool)


def curve_summary(member_dirs, rungs, checkpoints) -> tuple:
    """Mean inner-fit curves per rung (train and inner validation) over members and inner folds."""
    n_rungs = len(rungs)
    sums = {}
    counts = {}
    for mdir in member_dirs:
        with open(mdir / "curves.csv", newline="") as handle:
            for row in csv.DictReader(handle):
                if not row["fit"].startswith("inner"):
                    continue
                key = (int(row["rung"]), int(row["round"]))
                vec = np.array([float(row["train_logloss"]), float(row["train_auprc"]),
                                float(row["valid_logloss"]), float(row["valid_auprc"])])
                sums[key] = sums.get(key, 0.0) + vec
                counts[key] = counts.get(key, 0) + 1
    rows, table = [], {}
    for (rung, rnd), vec in sorted(sums.items()):
        mean = vec / counts[(rung, rnd)]
        table[(rung, rnd)] = mean
        rows.append({"rung": rung, "round": rnd, "n_fits": counts[(rung, rnd)], "train_logloss": float(mean[0]),
                     "train_auprc": float(mean[1]), "valid_logloss": float(mean[2]), "valid_auprc": float(mean[3])})
    last = max(r for _rung, r in table)
    at = {}
    for rung in range(1, n_rungs + 1):
        per_round = np.array([table[(rung, i)] for i in range(1, last + 1)])
        at[rung] = {
            "checkpoints": {str(c): {"train_logloss": float(table[(rung, c)][0]), "train_auprc": float(table[(rung, c)][1]),
                                     "valid_logloss": float(table[(rung, c)][2]), "valid_auprc": float(table[(rung, c)][3])}
                           for c in checkpoints if (rung, c) in table},
            "best_valid_logloss_round": int(per_round[:, 2].argmin() + 1),
            "best_valid_auprc_round": int(per_round[:, 3].argmax() + 1)}
    deltas = {}
    for rung in range(2, n_rungs + 1):
        a, b = table[(rung - 1, last)], table[(rung, last)]
        deltas[f"rung{rung}_minus_rung{rung - 1}_at_round_{last}"] = {
            "train_logloss": float(b[0] - a[0]), "train_auprc": float(b[1] - a[1]),
            "valid_logloss": float(b[2] - a[2]), "valid_auprc": float(b[3] - a[3])}
    return rows, at, deltas


def run_summarize(args) -> dict:
    base = hr.load_config(args.config, args.config_sha256)
    ch = load_challenger_config(args.challenger_config, args.challenger_config_sha256, base)
    sdir = Path(args.herg_split_dir)
    hashes = {"config": args.config_sha256, "challenger_config": args.challenger_config_sha256,
              "structures_dev": sr.verify_hash("structures_dev", sdir / "structures_dev.csv", args.structures_dev_sha256),
              "dev_fold_assignments": sr.verify_hash("dev_fold_assignments", sdir / "dev_fold_assignments.csv", args.folds_sha256),
              "race_predictions": sr.verify_hash("race predictions", args.race_predictions, args.race_predictions_sha256)}
    clear_ik = None
    if args.clear_functional_csv:
        hashes["clear_functional"] = sr.verify_hash("clear functional list", args.clear_functional_csv,
                                                    args.clear_functional_sha256)
        clear_ik = {row["ik"] for row in td.read_csv_rows(args.clear_functional_csv)}
    dev = hd.read_structures(sdir / "structures_dev.csv")
    ik_index = {s["ik"]: i for i, s in enumerate(dev)}
    if len(ik_index) != len(dev):
        raise ChallengerStop("Duplicate structure keys in the development table.")
    n = len(dev)
    labels = np.array([s["labels"][hd.ENDPOINT] for s in dev], dtype=int)
    code_of = {g: i for i, g in enumerate(dict.fromkeys(s["group"] for s in dev))}
    group_codes = np.array([code_of[s["group"]] for s in dev], dtype=int)
    run_dir = Path(args.run_dir)
    state = td.read_json(run_dir / "run_state.json")
    for key in ("config", "structures_dev", "dev_fold_assignments", "challenger_config", "race_predictions"):
        if state["hashes"].get(key) != hashes[key]:
            raise ChallengerStop(f"Input hash {key} differs from the run directory's.")
    mdirs = sorted((run_dir / "members").glob("cell_*"))
    if any(not (m / "DONE").exists() for m in mdirs):
        raise ChallengerStop("A member directory is unfinished.")
    members_data = [load_member_dir(m) for m in mdirs]
    n_expected = base["members"]["n_members"]
    if len(members_data) != n_expected:
        raise ChallengerStop(f"{len(members_data)} members found, expected {n_expected}.")
    n_rungs = len(ch["rungs"])
    out_dir = tr.new_output_dir(args.out_dir)
    wr = ch["win_rule"]
    target = float(wr["target_fpr"])

    inner_auprc_all = {int(d["member"]["cell_index"]): {r: td.binary_metrics(d["y_train"], d["inner"][r - 1])["auprc"]
                                                          for r in range(1, n_rungs + 1)} for d in members_data}
    sel = {cell: select_rung(v) for cell, v in inner_auprc_all.items()}
    rung1 = {cell: 1 for cell in sel}
    index_obj = {"index": ik_index}
    comp_challenger = ladder_comparison_a(members_data, ch, index_obj, sel, target)
    a = summarize_comparison_a(comp_challenger, group_codes, n, wr)
    fixed = {}
    for r in range(2, n_rungs + 1):
        fixed_sel = {cell: r for cell in sel}
        fixed[f"rung{r}_fixed"] = summarize_comparison_a(ladder_comparison_a(members_data, ch, index_obj, fixed_sel, target),
                                                          group_codes, n, wr)

    saved_pooled = pooled_from_saved(read_saved_c(args.race_predictions), ik_index, n)
    pool_r1 = pooled_scores(members_data, rung1, ik_index, n)
    pool_ch = pooled_scores(members_data, sel, ik_index, n)
    b_c = pooled_operating_point(saved_pooled, labels, target)
    b_r1 = pooled_operating_point(pool_r1, labels, target)
    b_ch = pooled_operating_point(pool_ch, labels, target)
    b_fixed = {f"rung{r}_fixed": pooled_operating_point(pooled_scores(members_data, {c: r for c in sel}, ik_index, n),
                                                       labels, target) for r in range(2, n_rungs + 1)}
    b_gain = b_ch["recall"] - b_c["recall"]
    win = evaluate_win_rule(wr, a, b_gain, b_ch["auprc"], b_c["auprc"])

    smiles = [s["SMILES"] for s in dev]
    basic = basic_amine_flags(smiles, ch["subgroups"]["basic_amine_smarts"])
    flags = {"C_saved": saved_pooled > b_c["cutoff"], "rung1": pool_r1 > b_r1["cutoff"], "challenger": pool_ch > b_ch["cutoff"]}
    groups_sub = {"all_blockers": np.ones(n, dtype=bool), "non_basic": ~basic, "basic": basic}
    if clear_ik is not None:
        clear_mask = np.array([s["ik"] in clear_ik for s in dev], dtype=bool)
        groups_sub["clear_functional"] = clear_mask
        groups_sub["clear_functional_non_basic"] = clear_mask & ~basic
    subgroups = {name: subgroup_counts(flags, labels, mask) for name, mask in groups_sub.items()}

    mdir_paths = [m for m in mdirs]
    curve_rows_out, curve_at, curve_deltas = curve_summary(mdir_paths, ch["rungs"], ch["curves"]["checkpoints"])
    td.write_csv_exclusive(out_dir / "curves_summary.csv",
                           ("rung", "round", "n_fits", "train_logloss", "train_auprc", "valid_logloss", "valid_auprc"),
                           curve_rows_out)
    member_rows = []
    for r in comp_challenger["per_member"]:
        member_rows.append({**r, **{f"inner_auprc_rung{k}": v for k, v in inner_auprc_all[r["cell_index"]].items()}})
    cols = tuple(member_rows[0].keys())
    td.write_csv_exclusive(out_dir / "member_table.csv", cols, member_rows)
    summary = {
        "mode": "challenger_summary", "dev_evidence_only": True, "sealed_file_loaded": False, "input_sha256": hashes,
        "script_sha256": td.sha256_file(__file__), "n_members": len(members_data), "note": NOTE,
        "rung_selection_counts": {str(r): sum(1 for v in sel.values() if v == r) for r in range(1, n_rungs + 1)},
        "mean_inner_pooled_auprc_by_rung": {str(r): float(np.mean([v[r] for v in inner_auprc_all.values()]))
                                           for r in range(1, n_rungs + 1)},
        "comparison_a_challenger_vs_rung1": a, "comparison_a_fixed_rungs_descriptive": fixed,
        "comparison_b_pooled_at_target_fpr": {"target_fpr": target, "C_saved": b_c, "rung1": b_r1, "challenger": b_ch,
                                              "fixed_rungs_descriptive": b_fixed, "recall_gain_challenger_minus_C": b_gain},
        "rung1_reproduces_saved_C_pooled_auprc_difference": b_r1["auprc"] - b_c["auprc"],
        "win_rule": win, "subgroups_at_comparison_b_operating_points": subgroups,
        "curves": {"checkpoints": curve_at, "deltas": curve_deltas},
        "reference_C": ch["reference_C"], "outputs": ["member_table.csv", "curves_summary.csv"],
        "hostname": socket.gethostname(),
    }
    td.write_json_exclusive(out_dir / "challenger_summary.json", summary)
    return summary



# ------------------------------------------------------------------------------------------------ test mode (D070)
def recompute_cutoff(table_rows, floor: float, min_flagged: int) -> dict:
    """The D068 section 5 rule on a dev threshold table: highest recall with precision >= floor and flagged >= minimum;
    ties go to the lowest cutoff. Returns the qualifying row or raises when none qualifies."""
    rows = [{k: float(v) for k, v in r.items()} for r in table_rows]
    q = [r for r in rows if r["precision"] >= floor and r["flagged"] >= min_flagged]
    if not q:
        raise ChallengerStop("No cutoff qualifies under the precision floor and the minimum flagged count.")
    best = max(r["recall"] for r in q)
    return min((r for r in q if r["recall"] == best), key=lambda r: r["cutoff"])


def load_head(path, expected_sha256: str, ch: dict, table_path, table_sha256: str) -> dict:
    """The frozen head config. The parameters must equal rung 3 of the challenger config, and the frozen cutoff must equal
    the cutoff recomputed from the dev table (verified by hash) under the recorded floor and minimum flagged count."""
    sr.verify_hash("head config", path, expected_sha256)
    raw = td.read_json(path)
    for key in ("decision_ref", "head", "score_rule", "threshold"):
        if key not in raw:
            raise ChallengerStop(f"The head config is missing '{key}'.")
    if raw["head"].get("kind") != "lgbm_embedding" or raw["head"].get("rung") != 3:
        raise ChallengerStop("The head config must name the lgbm_embedding head at rung 3.")
    if raw["head"]["params"] != lgbm_params(ch, 3):
        raise ChallengerStop("The head parameters differ from rung 3 of the challenger config.")
    th = raw["threshold"]
    if th.get("status") != "ok" or not isinstance(th.get("value"), float) or not str(th.get("decision_ref", "")).strip():
        raise ChallengerStop("The head config needs a frozen cutoff with status 'ok' and a decision reference.")
    if th["table_sha256"] != table_sha256:
        raise ChallengerStop("The head config names a different dev table than the one supplied.")
    sr.verify_hash("dev threshold table", table_path, table_sha256)
    row = recompute_cutoff(td.read_csv_rows(table_path), float(th["precision_floor"]), int(th["min_flagged"]))
    if row["cutoff"] != th["value"]:
        raise ChallengerStop(f"Frozen cutoff {th['value']!r} differs from the recomputed {row['cutoff']!r}.")
    return raw


def sealed_ensemble_report(sealed: dict, mean_p, stack, cutoff: float, priors) -> dict:
    """Per partition: ensemble metrics, calls at the frozen cutoff, diagnostics, and the member AUPRC spread."""
    out, offset = {}, 0
    for name in hr.SEALED_NAMES:
        structs = sealed[name]
        n = len(structs)
        y = np.array([st["labels"][hd.ENDPOINT] for st in structs], dtype=int)
        rep = hr.partition_report(structs, mean_p[offset:offset + n], cutoff, priors)
        rep["member_auprc"] = td.mean_sd([td.binary_metrics(y, stack[i, offset:offset + n])["auprc"]
                                          for i in range(stack.shape[0])])
        out[name] = rep
        offset += n
    return out


def run_test(args, ops=None, builder=None) -> dict:
    timing_only = args.timing_only_cell is not None
    if args.authorize_inference is not True:
        raise ChallengerStop("Scoring on the frozen encoders is not authorized.")
    if not timing_only and args.authorize_sealed_scoring is not True:
        raise ChallengerStop("Scoring the sealed partitions needs --authorize-sealed-scoring.")
    if timing_only and args.authorize_sealed_scoring:
        raise ChallengerStop("--timing-only-cell never touches sealed files; do not pass --authorize-sealed-scoring.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    base = hr.load_config(args.config, args.config_sha256)
    ch = load_challenger_config(args.challenger_config, args.challenger_config_sha256, base)
    head = load_head(args.head_config, args.head_config_sha256, ch, args.dev_threshold_table, args.dev_threshold_table_sha256)
    params, cutoff = head["head"]["params"], float(head["threshold"]["value"])
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = hr.load_dev(args, base)
    hashes.update({"challenger_config": args.challenger_config_sha256, "head_config": args.head_config_sha256,
                   "dev_threshold_table": args.dev_threshold_table_sha256})
    run_dir = Path(args.dev_run_dir)
    state = td.read_json(run_dir / "run_state.json")
    for key, mine in (("challenger_config", args.challenger_config_sha256), ("structures_dev", hashes["structures_dev"]),
                      ("dev_fold_assignments", hashes["dev_fold_assignments"]), ("config", args.config_sha256)):
        if state["hashes"].get(key) != mine:
            raise ChallengerStop(f"The dev run directory was made with a different {key}.")
    sealed, all_sealed = {}, []
    if not timing_only:
        paths = {"holdout": (args.structures_holdout, args.structures_holdout_sha256),
                 "external_test_I": (args.structures_external_test_i, args.structures_external_test_i_sha256),
                 "external_test_II": (args.structures_external_test_ii, args.structures_external_test_ii_sha256),
                 "external_test_III": (args.structures_external_test_iii, args.structures_external_test_iii_sha256)}
        for name in hr.SEALED_NAMES:
            path, sha = paths[name]
            hashes[f"structures_{name}"] = sr.verify_hash(f"structures_{name}", path, sha)
            sealed[name] = hd.read_structures(path)
        all_sealed = [dict(s, partition=name) for name in hr.SEALED_NAMES for s in sealed[name]]
    members = sorted(sr.select_members(args, base, tp), key=lambda m: m["cell_index"])
    if timing_only:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise ChallengerStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    ops = tp.load_ops() if ops is None else ops
    import lightgbm

    tol = ch["reproduction"]["tolerance"]
    started, stack, member_rows = time.time(), [], []
    ordered = sorted({s["SMILES"] for s in list(dev) + all_sealed})
    spec = {"kind": "lgbm_embedding", "params": params}
    for member in members:
        emb = sr.embed_member(ops, builder, member, args, ordered, tp)
        lookup = sr.make_lookup(ordered, emb["matrix"])
        train, val = sr.split_by_fold(dev, folds, member)
        y_train = np.array([s["labels"][hd.ENDPOINT] for s in train], dtype=int)
        t3 = time.time()
        head_fit = ta.fit_head(spec, lookup([s["SMILES"] for s in train]), y_train, member["seed"], args.lgbm_threads, {})
        dev_pred = head_fit["predict"](lookup([s["SMILES"] for s in val]))
        saved = np.load(run_dir / "members" / f"cell_{member['cell_index']:03d}" / "arrays.npz", allow_pickle=False)
        if list(saved["ik_val"]) != [s["ik"] for s in val]:
            raise ChallengerStop(f"Cell {member['cell_index']}: validation order differs from the saved dev run.")
        diff = float(np.max(np.abs(dev_pred - saved["outer"][2])))
        if diff > tol:
            raise ChallengerStop(f"Cell {member['cell_index']}: rung 3 differs from the saved dev predictions by {diff:.3e} "
                                 f"(> {tol}); stopped before scoring any sealed partition.")
        if all_sealed:
            stack.append(head_fit["predict"](lookup([s["SMILES"] for s in all_sealed])))
        emb["timing"]["head_seconds"] = time.time() - t3
        emb["timing"]["member_seconds"] = time.time() - emb["t0"]
        member_rows.append({**member, "state_sha256": emb["state_sha256"], "gate": emb["gate"], "timing": emb["timing"],
                            "rung3_vs_saved_dev_max_abs_diff": diff})
        print(f"cell {member['cell_index']}: member {emb['timing']['member_seconds']:.1f} s, rung 3 vs saved dev max |diff| "
              f"{diff:.2e}", flush=True)
    common = {"decision_ref": head["decision_ref"], "cutoff": cutoff, "score_rule": head["score_rule"],
              "input_sha256": hashes, "script_sha256": td.sha256_file(__file__), "lightgbm_version": lightgbm.__version__,
              "lgbm_threads": args.lgbm_threads, "torch_threads": args.torch_threads, "batch_size": args.batch_size,
              "accelerator": args.accelerator, "reference_tolerance": args.reference_tolerance,
              "hostname": socket.gethostname()}
    if timing_only:
        r = member_rows[0]
        n = base["members"]["n_members"]
        n_sealed_est = args.sealed_structures_estimate
        embed_rate = r["timing"]["embed_seconds"] / len(ordered)
        per_member = r["timing"]["member_seconds"] + embed_rate * n_sealed_est
        record = {"mode": "test_timing_only_dev", "cell_index": r["cell_index"], "timing": r["timing"], "n_embedded_dev_only": len(ordered),
                  "sealed_structures_estimate": n_sealed_est, "per_member_seconds_with_sealed_embedding": per_member,
                  "n_members": n, "extrapolated_total_seconds": per_member * n,
                  "extrapolation_rule": "dev-only member seconds plus the measured per-structure embedding rate times the estimated sealed structure count, times 75; not a guarantee",
                  "requested_wall_seconds": args.requested_wall_seconds, "gate": r["gate"],
                  "rung3_vs_saved_dev_max_abs_diff": r["rung3_vs_saved_dev_max_abs_diff"], "reproduction_tolerance": tol,
                  "sealed_file_loaded": False, "total_seconds_including_setup": time.time() - started, **common}
        if args.requested_wall_seconds is not None:
            record["extrapolated_fraction_of_requested_wall"] = record["extrapolated_total_seconds"] / args.requested_wall_seconds
            record["fits_requested_wall"] = bool(record["extrapolated_total_seconds"] < args.requested_wall_seconds)
        td.write_json_exclusive(out_dir / f"herg_test_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    stack = np.stack(stack, axis=0)
    mean_p = stack.mean(axis=0)
    report = sealed_ensemble_report(sealed, mean_p, stack, cutoff, hr.priors_of(base))
    td.write_csv_exclusive(out_dir / "herg_sealed_ensemble.csv",
                           ("partition", "ik", "label", "slice", "in_pool", "in_train_block", "p_mean"),
                           [{"partition": s["partition"], "ik": s["ik"], "label": s["labels"][hd.ENDPOINT], "slice": s["slice"],
                             "in_pool": s["in_pool"], "in_train_block": s["in_train_block"], "p_mean": f"{p:.8f}"}
                            for s, p in zip(all_sealed, mean_p)])
    with open(out_dir / "herg_sealed_member_probs.npy", "xb") as handle:
        np.save(handle, stack)
    manifest = {"mode": "challenger_sealed_test", "n_members": len(member_rows), "partitions": report,
                "members": member_rows, "sealed_file_loaded": True,
                "note": ("each sealed partition scored once with the head and cutoff frozen from development data alone; "
                         "75-member ensemble mean; external sets reported separately and never pooled; sets I and II are tiny "
                         "and descriptive only; " + hr.SLICE_NOTE),
                "outputs": ["herg_sealed_ensemble.csv", "herg_sealed_member_probs.npy"], **common}
    td.write_json_exclusive(out_dir / "herg_sealed_summary.json", manifest)
    return manifest


# ------------------------------------------------------------------------------------------------ cli
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    run = sub.add_parser("run", help="encoder inference plus the nested ladder for the 75 members")
    for name in ("config", "config-sha256", "challenger-config", "challenger-config-sha256", "herg-split-dir",
                 "structures-dev-sha256", "folds-sha256", "run-root", "dataset", "dataset-sha256", "original-split",
                 "original-split-sha256", "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "race-predictions", "race-predictions-sha256", "out-dir"):
        run.add_argument(f"--{name}", required=True)
    run.add_argument("--trial-index", required=True, type=int)
    run.add_argument("--reference-tolerance", required=True, type=float)
    run.add_argument("--batch-size", required=True, type=int)
    run.add_argument("--lgbm-threads", required=True, type=int)
    run.add_argument("--torch-threads", required=True, type=int)
    run.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    run.add_argument("--authorize-inference", action="store_true")
    run.add_argument("--timing-only-cell", type=int, default=None)
    run.add_argument("--requested-wall-seconds", type=float, default=None)
    run.add_argument("--resume", action="store_true")
    summ = sub.add_parser("summarize", help="rung choice, comparisons A and B, win rule, curves and subgroups; no model")
    for name in ("config", "config-sha256", "challenger-config", "challenger-config-sha256", "herg-split-dir",
                 "structures-dev-sha256", "folds-sha256", "race-predictions", "race-predictions-sha256", "run-dir",
                 "out-dir"):
        summ.add_argument(f"--{name}", required=True)
    summ.add_argument("--clear-functional-csv", default=None)
    summ.add_argument("--clear-functional-sha256", default=None)
    test = sub.add_parser("test", help="D070: the frozen rung 3 head on the sealed partitions (separately authorized)")
    for name in ("config", "config-sha256", "challenger-config", "challenger-config-sha256", "herg-split-dir",
                 "structures-dev-sha256", "folds-sha256", "run-root", "dataset", "dataset-sha256", "original-split",
                 "original-split-sha256", "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "head-config", "head-config-sha256", "dev-threshold-table",
                 "dev-threshold-table-sha256", "dev-run-dir", "out-dir"):
        test.add_argument(f"--{name}", required=True)
    test.add_argument("--trial-index", required=True, type=int)
    test.add_argument("--reference-tolerance", required=True, type=float)
    test.add_argument("--batch-size", required=True, type=int)
    test.add_argument("--lgbm-threads", required=True, type=int)
    test.add_argument("--torch-threads", required=True, type=int)
    test.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    test.add_argument("--authorize-inference", action="store_true")
    test.add_argument("--authorize-sealed-scoring", action="store_true")
    test.add_argument("--timing-only-cell", type=int, default=None)
    test.add_argument("--requested-wall-seconds", type=float, default=None)
    test.add_argument("--sealed-structures-estimate", type=int, default=3354)
    for name in ("structures-holdout", "structures-holdout-sha256", "structures-external-test-i",
                 "structures-external-test-i-sha256", "structures-external-test-ii",
                 "structures-external-test-ii-sha256", "structures-external-test-iii",
                 "structures-external-test-iii-sha256"):
        test.add_argument(f"--{name}", default=None)
    args = parser.parse_args(argv)
    try:
        if args.mode == "test" and args.timing_only_cell is None and any(
                getattr(args, k) is None for k in ("structures_holdout", "structures_holdout_sha256",
                                                   "structures_external_test_i", "structures_external_test_i_sha256",
                                                   "structures_external_test_ii", "structures_external_test_ii_sha256",
                                                   "structures_external_test_iii", "structures_external_test_iii_sha256")):
            raise ChallengerStop("The sealed scoring needs all four sealed structure files and their hashes.")
        result = (run_run(args) if args.mode == "run" else run_test(args) if args.mode == "test" else run_summarize(args))
    except (ChallengerStop, hd.HergDataError, td.TdiDataError, ta.ArmError) as exc:
        print(f"STOP: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(_printable(result), indent=1, default=str))
    return 0


def _printable(result: dict) -> dict:
    if result.get("mode") == "challenger_summary":
        keep = ("mode", "n_members", "rung_selection_counts", "mean_inner_pooled_auprc_by_rung", "win_rule",
                "rung1_reproduces_saved_C_pooled_auprc_difference")
        out = {k: result[k] for k in keep}
        out["comparison_a_challenger_vs_rung1"] = result["comparison_a_challenger_vs_rung1"]
        out["comparison_b_pooled_at_target_fpr"] = {
            k: v for k, v in result["comparison_b_pooled_at_target_fpr"].items() if k != "fixed_rungs_descriptive"}
        return out
    if result.get("mode") == "challenger_sealed_test":
        return {k: result[k] for k in ("mode", "n_members", "cutoff", "partitions", "sealed_file_loaded")}
    return result


if __name__ == "__main__":
    sys.exit(main())
