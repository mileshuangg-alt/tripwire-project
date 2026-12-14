"""pkasolver-lite coverage on the frozen PPB development structures (Tripwire-CYP-016, optional pKa feature check).

Question answered: how often does the full pkasolver pipeline (Dimorphite enumeration, site detection, 25-model
ensemble) return a usable pKa on the development compounds? Nothing is fitted, no PPB label is used, and no sealed
file is read. The binding band (from the measured percent bound) is used only to group the coverage counts.

Inputs (all hash-verified): the label-free development input written by cplogd_bench `prepare` (ik, SMILES) and the
frozen development structures (`structures_dev.csv`, for the band and ceiling flags only).

Order of work:
  1. The pinned source tree, archive and both input files are hash-checked.
  2. Smoke gate: the same four public molecules as pka_smoke (benzoic acid, propranolol, toluene, unparseable) through
     the full pipeline on the native stack, with pka_smoke's own checks and ranges. If any check fails nothing is run
     on the development structures. (The package's five-anchor gate is diagnostic only under D062 and is not used.)
  3. Each development structure runs in its own fresh empty working directory (the library hands data between steps
     through ./test.pkl), in a worker process with a per-structure time limit. Results are appended to a JSONL file as
     they arrive, so a stopped run keeps what it finished.
  4. Report: outcome counts by band (the >=99.9 band split into below-ceiling and at-ceiling rows), every
     below-ceiling and at-ceiling tail row individually, site-count distribution, flags (polyprotic, unusual charge,
     salts/fragments, out-of-range sites), and a descriptive summary of the derived expected net charge at pH 7.4.
     No coverage threshold is set here and no feature definition is adopted.

Every returned site also carries its protonated/deprotonated pair (see pair_record) so selected sites can be audited
from the saved rows without rerunning (added after a first full run whose rows kept only kind, pKa, SD and centre).

Outcome classes: "sites" (>=1 site), "no_site" (empty result), "failure" (parse failure, exception or non-list result),
"timeout" (per-structure limit reached). A failure or timeout is never counted as no_site.

--limit N runs N evenly spaced structures (deterministic) as a timing check only; it prints measured seconds per
structure and an extrapolation, and its report is marked partial.

Limitation of the time limit: it is enforced with a signal alarm inside the worker, which interrupts Python code but
cannot interrupt a long single native call until that call returns; a stuck native call can exceed the limit.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import signal
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pka_smoke as ps  # noqa: E402
from pka_smoke import PIN, SmokeStop, package_tree_digest, prepare_environment  # noqa: E402

DEV_INPUT_SHA256 = "307df0094f210476d2a8d49cded5a7c47fed4d2985c17a2d44ddcf5abbad9012"
STRUCTURES_DEV_SHA256 = "65a3bd1a3511446f73f1a747a86380a3f48e67b73fa26e775b70571a08df3e06"
BAND_EDGES = (90.0, 99.0, 99.9)      # D059 percent-bound bands
BAND_LABELS = ("<90", "90-<99", "99-<99.9", ">=99.9 below ceiling", ">=99.9 at ceiling")
OUTCOMES = ("sites", "no_site", "failure", "timeout")
POLYPROTIC_MIN_SITES = 3
SITE_RANGE = (0.5, 13.5)             # the pipeline's enumeration range (pka_smoke.PH_RANGE_NOTE)


class CoverageStop(RuntimeError):
    pass


class StructureTimeout(BaseException):
    """BaseException so the harness's `except Exception` around the library call does not swallow it."""


# ------------------------------------------------------------------------------------------ pure helpers
def band_of(pb: float, ceiling: int) -> str:
    if pb < BAND_EDGES[0]:
        return BAND_LABELS[0]
    if pb < BAND_EDGES[1]:
        return BAND_LABELS[1]
    if pb < BAND_EDGES[2]:
        return BAND_LABELS[2]
    return BAND_LABELS[4] if ceiling else BAND_LABELS[3]


def evenly_spaced(n_total: int, n: int) -> list:
    """Deterministic, evenly spaced indices for a timing check."""
    if n <= 0 or n >= n_total:
        return list(range(n_total))
    return sorted({min(n_total - 1, (i * n_total) // n) for i in range(n)})


def structure_flags(smiles: str, sites) -> dict:
    """Descriptive flags from the input SMILES and the returned sites (no model, RDKit only for the SMILES)."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    charged = bool(mol is not None and any(a.GetFormalCharge() != 0 for a in mol.GetAtoms()))
    return {"multi_fragment": "." in smiles, "charged_input": charged,
            "polyprotic": len(sites) >= POLYPROTIC_MIN_SITES,
            "site_out_of_range": any(not (SITE_RANGE[0] <= s["pka"] <= SITE_RANGE[1]) for s in sites)}


def pair_record(prot, deprot, idx: int, input_mol=None) -> dict:
    """Everything needed to trace a selected site later without rerunning: the protonated/deprotonated pair as plain
    and as atom-mapped SMILES (map number = atom index + 1 in the pipeline's own molecule, so the reaction-centre index
    is unambiguous), the centre atom's element, charge and hydrogens in both states, and whether the pipeline
    molecule's element sequence equals the input SMILES' (a necessary, not sufficient, sign that the indices share the
    input numbering)."""
    from rdkit import Chem

    def mapped(m):
        c = Chem.Mol(m)
        for a in c.GetAtoms():
            a.SetAtomMapNum(a.GetIdx() + 1)
        return Chem.MolToSmiles(c)

    cp, cd = prot.GetAtomWithIdx(int(idx)), deprot.GetAtomWithIdx(int(idx))
    rec = {"protonated_smiles": Chem.MolToSmiles(prot), "deprotonated_smiles": Chem.MolToSmiles(deprot),
           "protonated_mapped": mapped(prot), "deprotonated_mapped": mapped(deprot), "center": int(idx),
           "center_symbol": cp.GetSymbol(), "center_charge_prot": cp.GetFormalCharge(),
           "center_charge_deprot": cd.GetFormalCharge(), "center_hs_prot": cp.GetTotalNumHs(),
           "center_hs_deprot": cd.GetTotalNumHs(), "n_atoms_prot": prot.GetNumAtoms(),
           "n_atoms_deprot": deprot.GetNumAtoms()}
    if input_mol is not None:
        rec["frame_matches_input_elements"] = ([a.GetSymbol() for a in input_mol.GetAtoms()] ==
                                               [a.GetSymbol() for a in prot.GetAtoms()])
    return rec


def count_by_band(records) -> dict:
    out = {b: {"n": 0, **{o: 0 for o in OUTCOMES}} for b in BAND_LABELS}
    for r in records:
        out[r["band"]]["n"] += 1
        out[r["band"]][r["outcome"]] += 1
    return out


def site_count_table(records) -> dict:
    """Distribution of the number of sites among structures that returned sites or no_site (0, 1, 2, 3+)."""
    t = {"0": 0, "1": 0, "2": 0, "3+": 0}
    for r in records:
        if r["outcome"] in ("sites", "no_site"):
            n = len(r["sites"])
            t["3+" if n >= 3 else str(n)] += 1
    return t


def charge_summary(values) -> dict:
    """Descriptive summary of expected net charge at pH 7.4 (no feature decision)."""
    if not values:
        return {"n": 0}
    v = sorted(values)
    q = statistics.quantiles(v, n=4) if len(v) >= 2 else [v[0]] * 3
    return {"n": len(v), "min": v[0], "q1": q[0], "median": q[1], "q3": q[2], "max": v[-1],
            "n_abs_gt_0.5": sum(abs(x) > 0.5 for x in v)}


def charge_by_band(records) -> dict:
    out = {}
    for b in BAND_LABELS:
        out[b] = charge_summary([r["expected_charge_ph7_4"] for r in records
                                 if r["band"] == b and r.get("expected_charge_ph7_4") is not None])
    return out


def timing_extrapolation(seconds, n_total: int, workers: int) -> dict:
    """Extrapolated wall time for all structures from measured per-structure seconds (an estimate, not a measurement)."""
    if not seconds:
        return {"n_measured": 0}
    mean, worst = sum(seconds) / len(seconds), max(seconds)
    return {"n_measured": len(seconds), "mean_s": mean, "median_s": statistics.median(seconds), "max_s": worst,
            "workers": workers, "extrapolated_total_s_mean": mean * n_total / workers,
            "extrapolated_total_s_if_all_were_max": worst * n_total / workers}


def file_sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_inputs(dev_input: Path, structures_dev: Path) -> list:
    """Join the label-free input to the band/ceiling flags; refuse any mismatch."""
    with open(structures_dev, newline="") as fh:
        meta = {r["ik"]: r for r in csv.DictReader(fh)}
    rows = []
    with open(dev_input) as fh:
        for line in fh:
            ik, smi = line.rstrip("\n").split("\t")
            if ik not in meta:
                raise CoverageStop(f"input structure {ik} is not in structures_dev.csv")
            pb, ceil = float(meta[ik]["PB"]), int(meta[ik]["ceiling"])
            rows.append({"ik": ik, "smiles": smi, "pb": pb, "ceiling": ceil, "band": band_of(pb, ceil)})
    if len(rows) != len(meta) or len({r["ik"] for r in rows}) != len(rows):
        raise CoverageStop("input and structures_dev.csv differ in size or contain duplicate keys")
    return rows


# ------------------------------------------------------------------------------------------ worker side
_STATE = {}


def _alarm(signum, frame):
    raise StructureTimeout()


def worker_init(source_dir: str):
    prepare_environment(source_dir)
    import torch
    from pkasolver.query import QueryModel, calculate_microstate_pka_values

    torch.set_num_threads(1)
    _STATE["model"] = QueryModel()
    _STATE["calc"] = calculate_microstate_pka_values


def worker_run(item: dict, timeout_s: int) -> dict:
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(int(timeout_s))
    t0 = time.time()
    captured = {}

    def calc(mol, query_model=None, **kw):          # keeps the library's states so the pairs can be saved
        res = _STATE["calc"](mol, query_model=query_model, **kw)
        captured["res"] = res
        return res

    try:
        out = ps.run_one(item["ik"], item["smiles"], _STATE["model"], calc)
        if out["outcome"] == "sites":
            from rdkit import Chem

            res, in_mol = captured["res"], Chem.MolFromSmiles(item["smiles"])
            if len(res) != len(out["sites"]):
                raise RuntimeError("captured states and recorded sites differ in number")
            for site, st in zip(out["sites"], res):
                site["pair"] = pair_record(st.protonated_mol, st.deprotonated_mol, st.reaction_center_idx, in_mol)
    except StructureTimeout:
        out = {"outcome": "timeout", "reason": f"exceeded {timeout_s} s", "sites": []}
    finally:
        signal.alarm(0)
    out["seconds"] = time.time() - t0
    out.update({"ik": item["ik"], "smiles": item["smiles"], "pb": item["pb"], "ceiling": item["ceiling"],
                "band": item["band"]})
    out.pop("name", None)
    out["flags"] = structure_flags(item["smiles"], out["sites"])
    return out


# ------------------------------------------------------------------------------------------ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-dir", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--dev-input", required=True, help="dev_input.tsv from cplogd_bench prepare")
    ap.add_argument("--structures-dev", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=300, help="per-structure limit in seconds")
    ap.add_argument("--limit", type=int, default=None, help="timing check on N evenly spaced structures")
    args = ap.parse_args(argv)
    src = Path(args.source_dir)
    if file_sha256(args.archive) != PIN["archive_sha256"]:
        raise SmokeStop("archive hash differs from the pin")
    tree = package_tree_digest(src / "pkasolver")
    if tree != PIN["package_tree_sha256"]:
        raise SmokeStop(f"package tree digest {tree} != pinned")
    if file_sha256(args.dev_input) != DEV_INPUT_SHA256:
        raise CoverageStop("dev_input hash differs from the recorded one")
    if file_sha256(args.structures_dev) != STRUCTURES_DEV_SHA256:
        raise CoverageStop("structures_dev hash differs from the recorded one")
    items = read_inputs(Path(args.dev_input), Path(args.structures_dev))
    n_all = len(items)
    chosen = evenly_spaced(n_all, args.limit) if args.limit else list(range(n_all))
    items = [items[i] for i in chosen]

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    prepare_environment(src)
    import torch
    from pkasolver.query import QueryModel, calculate_microstate_pka_values

    report = {"pin": PIN, "dev_input_sha256": DEV_INPUT_SHA256, "structures_dev_sha256": STRUCTURES_DEV_SHA256,
              "torch": torch.__version__, "python": sys.version.split()[0], "numpy": __import__("numpy").__version__,
              "stack": "native", "workers": args.workers, "timeout_s": args.timeout, "limit": args.limit,
              "n_dev": n_all, "n_run": len(items), "network": ps.network_probe(),
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}

    # 1. smoke gate on the full pipeline (native stack)
    model = QueryModel()
    results = [dict(ps.run_one(n, s, model, calculate_microstate_pka_values), role=r) for n, s, r in ps.MOLECULES]
    checks = ps.check_scores({r["name"]: r for r in results})
    report["smoke"] = {"checks": checks, "results": results}
    for c in checks:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"], "|", c["detail"])
    if not all(c["pass"] for c in checks):
        report["verdict"] = "SMOKE_FAIL"
        (out / "pka_coverage_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        print("SMOKE GATE: FAIL; no development structure run")
        print("PKA_COVERAGE_VERDICT: SMOKE_FAIL")
        return 1
    print("SMOKE GATE: PASS")
    del model

    # 2. development structures
    records, t0 = [], time.time()
    jsonl = out / "pka_coverage_rows.jsonl"
    ctx = get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx, initializer=worker_init,
                             initargs=(str(src),)) as pool, open(jsonl, "w") as fh:
        futures = [pool.submit(worker_run, it, args.timeout) for it in items]
        for k, fut in enumerate(as_completed(futures), 1):
            rec = fut.result()
            records.append(rec)
            fh.write(json.dumps(rec, sort_keys=True) + "\n")
            fh.flush()
            if k % 25 == 0 or k == len(items):
                print(f"{k}/{len(items)} done, {time.time() - t0:.0f}s elapsed", flush=True)
    records.sort(key=lambda r: r["ik"])
    report["seconds_wall"] = time.time() - t0
    report["timing"] = timing_extrapolation([r["seconds"] for r in records], n_all, args.workers)
    report["outcomes_by_band"] = count_by_band(records)
    report["outcome_totals"] = {o: sum(r["outcome"] == o for r in records) for o in OUTCOMES}
    report["site_counts"] = site_count_table(records)
    report["flag_counts"] = {k: sum(r["flags"][k] for r in records) for k in
                             ("multi_fragment", "charged_input", "polyprotic", "site_out_of_range")}
    report["expected_charge_ph7_4_by_band"] = charge_by_band(records)
    report["tail_rows"] = [{"ik": r["ik"], "pb": r["pb"], "band": r["band"], "outcome": r["outcome"],
                            "sites": [(s["kind"], round(s["pka"], 2)) for s in r["sites"]], "reason": r["reason"]}
                           for r in records if r["band"].startswith(">=99.9")]
    report["failure_reasons"] = sorted({r["reason"][:120] for r in records if r["outcome"] in ("failure", "timeout")})
    report["verdict"] = "PARTIAL (timing check only)" if args.limit else "COMPLETE (descriptive; no threshold set)"
    (out / "pka_coverage_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

    t = report["timing"]
    print(f"run {report['n_run']}/{n_all} structures, wall {report['seconds_wall']:.0f}s; per structure mean "
          f"{t['mean_s']:.1f}s median {t['median_s']:.1f}s max {t['max_s']:.1f}s; extrapolated total for {n_all} "
          f"with {args.workers} worker(s): {t['extrapolated_total_s_mean'] / 60:.0f} min (mean-based estimate)")
    print("totals:", report["outcome_totals"], "site counts:", report["site_counts"], "flags:", report["flag_counts"])
    for b, c in report["outcomes_by_band"].items():
        print(f"  {b:22s} n={c['n']:4d} " + " ".join(f"{o}={c[o]}" for o in OUTCOMES))
    print("PKA_COVERAGE_VERDICT:", report["verdict"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
