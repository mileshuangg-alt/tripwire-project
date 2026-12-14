"""Score pkasolver-lite against measured pKa values on the Novartis test set shipped with the pinned source
(data/Baltruschat/novartis_cleaned_mono_unique_notraindata.sdf), as the package's own evaluation does it
(Tripwire-CYP-016, optional pKa feature check). It replaces the five-anchor regression gate as the criterion for
whether pkasolver-lite may feed the PPB comparison; the anchors stay diagnostic only. No PPB model is fitted, no sealed
file is read, and no project structure is used: the molecules are the public Novartis benchmark.

Method (the package's own, called unmodified):
  - import_sdf -> conjugates_to_dataframe -> sort_conjugates (pkasolver.data) build the protonated/deprotonated pair
    for each record from the record's own structure (a pH 7.4 state), its `marvin_atom` reaction centre and its
    `marvin_pKa` (ChemAxon calculated value, used ONLY to decide which side is protonated, never as a target).
  - The target is the record's measured `pKa`.
  - Prediction: QueryModel (25 shipped checkpoints) via mol_to_paired_mol_data / dataset_to_dataloader /
    predict_pka_value, one record per batch, exactly the path of the package's own tests.
  - Native stack only (torch 1.12.1 / torch-geometric 2.0.1): no compatibility layer, no patch. Any other stack fails
    loudly when the checkpoints load.

Outcomes per record: "scored", "no_pair" (the package could not build a conjugate, or the two states have the same
charge at the reaction centre; never scored, never dropped silently) or "predict_failure". Metrics are over "scored"
records and the counts of the other classes are reported next to them.

The pass criterion is not set here: --max-mae is required (no default), so the tolerance is fixed by the caller before
the run. The published lite-model figures on this set (Mayr et al., Front. Chem. 2022: MAE 0.86, RMSE 1.13, monoprotic
only) are shown for reference and are not a threshold. Nothing is tuned after the run.

Also reported, for context only: MAE of the ChemAxon `marvin_pKa` against the measured value on the same records,
the MAE of predicting the training-free constant (mean of the measured values), and the overlap of this file with the
shipped training file (by stereo-stripped canonical SMILES), which tests the 'notraindata' claim in the file name.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import io
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pka_smoke import PIN, SmokeStop, package_tree_digest, prepare_environment  # noqa: E402

DATA_REL = "data/Baltruschat"
NOVARTIS_FILE = "novartis_cleaned_mono_unique_notraindata.sdf"
NOVARTIS_SHA256 = "c927b64f8f5819c9515286384a23abf8d682a4aaba5796b14f310e10a22019d6"
NOVARTIS_N = 280
TRAIN_FILE = "combined_training_datasets_unique.sdf"
TRAIN_SHA256 = "d03c831eb4e7234d514eee2ccfa62e80cb3b774410b18124c9f102cadcec8aea"
PUBLISHED_LITE_NOVARTIS = {"mae": 0.86, "rmse": 1.13}
NODE_FEATS = ["element", "formal_charge", "hybridization", "total_num_Hs", "aromatic_tag", "total_valence",
              "total_degree", "is_in_ring", "reaction_center", "smarts"]
EDGE_FEATS = ["bond_type", "is_conjugated", "rotatable"]


# ----------------------------------------------------------------------------------------------- pure metrics
def error_metrics(pred, true) -> dict:
    """MAE, RMSE, signed bias (pred - true), share within 1.0 unit, R^2 and worst absolute error."""
    n = len(pred)
    if n == 0 or n != len(true):
        raise SmokeStop(f"need equal, non-empty lists (got {n} and {len(true)})")
    err = [p - t for p, t in zip(pred, true)]
    mean_t = sum(true) / n
    ss_tot = sum((t - mean_t) ** 2 for t in true)
    ss_res = sum(e * e for e in err)
    return {"n": n, "mae": sum(abs(e) for e in err) / n, "rmse": math.sqrt(ss_res / n), "bias": sum(err) / n,
            "within_1": sum(abs(e) <= 1.0 for e in err) / n, "r2": (1.0 - ss_res / ss_tot) if ss_tot > 0 else None,
            "max_abs_error": max(abs(e) for e in err)}


def constant_baseline_mae(true) -> float:
    """MAE of predicting the mean of the measured values for every record (in-sample; context only)."""
    m = sum(true) / len(true)
    return sum(abs(t - m) for t in true) / len(true)


def by_group(rows, key) -> dict:
    """Metrics per value of `key` over scored rows."""
    groups = {}
    for r in rows:
        groups.setdefault(r[key], []).append(r)
    return {g: error_metrics([x["pred"] for x in v], [x["true"] for x in v]) for g, v in sorted(groups.items())}


def verdict(mae: float, max_mae: float) -> str:
    return "PASS" if mae <= max_mae else "FAIL"


def count_outcomes(records) -> dict:
    out = {"scored": 0, "no_pair": 0, "predict_failure": 0}
    for r in records:
        out[r["outcome"]] += 1
    return out


def same_reaction_centre_charge(prot, deprot, idx: int) -> bool:
    """True when the two states do NOT differ in formal charge at the reaction centre (an unusable pair)."""
    return prot.GetAtomWithIdx(idx).GetFormalCharge() == deprot.GetAtomWithIdx(idx).GetFormalCharge()


def canonical_no_stereo(mol) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(mol, isomericSmiles=False)


def overlap_count(test_smiles, train_smiles) -> dict:
    train = set(train_smiles)
    hits = [s for s in test_smiles if s in train]
    return {"n_test": len(test_smiles), "n_in_training": len(hits), "n_train_unique": len(train)}


def file_sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ----------------------------------------------------------------------------------------------- model path
def build_pairs(sdf_path: Path):
    """Run the package's own preprocessing and return its dataframe plus per-row unusable flags."""
    from pkasolver.data import conjugates_to_dataframe, import_sdf, sort_conjugates

    df = import_sdf(str(sdf_path))
    n_before = len(df)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        df = conjugates_to_dataframe(df, ph=7.4)
        # keep the originals: sort_conjugates drops ROMol/Conjugates
        originals = list(df["ROMol"]), list(df["Conjugates"])
        df = sort_conjugates(df)
    df["pKa"] = df["pKa"].astype(float)
    df["marvin_pKa"] = df["marvin_pKa"].astype(float)
    return df, originals, n_before, buf.getvalue()


def predict_rows(df, originals, model):
    from pkasolver.constants import EDGE_FEATURES, NODE_FEATURES
    from pkasolver.data import make_features_dicts, mol_to_paired_mol_data
    from pkasolver.ml import dataset_to_dataloader

    sel_n, sel_e = make_features_dicts(NODE_FEATURES, NODE_FEATS), make_features_dicts(EDGE_FEATURES, EDGE_FEATS)
    mols, convs = originals
    records = []
    for i in range(len(df.index)):
        idx = int(df.marvin_atom[i])
        rec = {"row": i, "smiles": df.ISO_SMI[i] if "ISO_SMI" in df else "", "marvin_atom": idx,
               "site_type": str(df.marvin_pKa_type[i]), "true": float(df.pKa[i]), "marvin_pka": float(df.marvin_pKa[i]),
               "pred": None, "ensemble_sd": None, "outcome": "", "reason": ""}
        prot, deprot = df.protonated[i], df.deprotonated[i]
        if (Chem_smiles(mols[i]) == Chem_smiles(convs[i])) or same_reaction_centre_charge(prot, deprot, idx):
            rec.update(outcome="no_pair", reason="conjugate not built or equal charge at reaction centre")
            records.append(rec)
            continue
        try:
            m = mol_to_paired_mol_data(prot, deprot, idx, sel_n, sel_e)
            got = model.predict_pka_value(dataset_to_dataloader([m], 1, shuffle=False))
            rec.update(pred=float(got[0]), ensemble_sd=float(got[1]), outcome="scored")
        except Exception as exc:
            rec.update(outcome="predict_failure", reason=f"{type(exc).__name__}: {str(exc)[:200]}")
        records.append(rec)
    return records


def Chem_smiles(mol) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(mol)


def load_smiles(path: Path) -> list:
    from rdkit import Chem

    out = []
    for mol in Chem.SDMolSupplier(str(path), sanitize=True):
        if mol is not None:
            out.append(canonical_no_stereo(mol))
    return out


def write_rows_csv(records, path: Path) -> None:
    cols = ["row", "smiles", "site_type", "marvin_atom", "true", "marvin_pka", "pred", "ensemble_sd", "outcome", "reason"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in records:
            w.writerow({c: r[c] for c in cols})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-dir", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--max-mae", type=float, required=True,
                    help="pass criterion on MAE over scored records, fixed before the run; no default")
    ap.add_argument("--limit", type=int, default=None,
                    help="score only the first N records (timing check only; the run is then marked a partial run "
                         "and cannot return PASS)")
    args = ap.parse_args(argv)
    src = Path(args.source_dir)
    if file_sha256(args.archive) != PIN["archive_sha256"]:
        raise SmokeStop("archive hash differs from the pin")
    tree = package_tree_digest(src / "pkasolver")
    if tree != PIN["package_tree_sha256"]:
        raise SmokeStop(f"package tree digest {tree} != pinned")
    sdf = src / DATA_REL / NOVARTIS_FILE
    if file_sha256(sdf) != NOVARTIS_SHA256:
        raise SmokeStop("Novartis file hash differs from the recorded one")
    prepare_environment(src)
    import torch
    from pkasolver.query import QueryModel

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    report = {"pin": PIN, "novartis_sha256": NOVARTIS_SHA256, "torch": torch.__version__,
              "python": sys.version.split()[0], "numpy": __import__("numpy").__version__, "stack": "native",
              "max_mae": args.max_mae, "limit": args.limit, "published_lite_novartis": PUBLISHED_LITE_NOVARTIS,
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    try:
        t0 = time.time()
        model = QueryModel()
        df, originals, n_before, _ = build_pairs(sdf)
        report["n_records_file"] = n_before
        if n_before != NOVARTIS_N:
            raise SmokeStop(f"expected {NOVARTIS_N} records, found {n_before}")
        if args.limit is not None:
            df = df.iloc[: args.limit].reset_index(drop=True)
            originals = (originals[0][: args.limit], originals[1][: args.limit])
        t1 = time.time()
        records = predict_rows(df, originals, model)
        report["seconds_setup"], report["seconds_predict"] = t1 - t0, time.time() - t1
        write_rows_csv(records, out / "novartis_rows.csv")
        report["outcomes"] = count_outcomes(records)
        scored = [r for r in records if r["outcome"] == "scored"]
        if not scored:
            raise SmokeStop("no record was scored")
        report["overall"] = error_metrics([r["pred"] for r in scored], [r["true"] for r in scored])
        report["by_site_type"] = by_group(scored, "site_type")
        report["context"] = {
            "marvin_mae_vs_measured": error_metrics([r["marvin_pka"] for r in scored], [r["true"] for r in scored])["mae"],
            "constant_mean_mae": constant_baseline_mae([r["true"] for r in scored])}
        if args.limit is None:
            train = src / DATA_REL / TRAIN_FILE
            if file_sha256(train) != TRAIN_SHA256:
                raise SmokeStop("training file hash differs from the recorded one")
            report["overlap_with_training"] = overlap_count(load_smiles(sdf), load_smiles(train))
            report["verdict"] = verdict(report["overall"]["mae"], args.max_mae)
        else:
            report["verdict"] = "PARTIAL (timing check only; no verdict)"
    except Exception as exc:
        report["verdict"] = "ERROR"
        report["error"] = f"{type(exc).__name__}: {str(exc)[:500]}"
        (out / "pka_novartis_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        raise
    (out / "pka_novartis_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    o = report["overall"]
    print(f"records in file {report['n_records_file']}; outcomes {report['outcomes']}")
    print(f"setup {report['seconds_setup']:.1f}s, predict {report['seconds_predict']:.1f}s")
    print(f"overall n={o['n']} MAE {o['mae']:.3f} RMSE {o['rmse']:.3f} bias {o['bias']:+.3f} within1 {o['within_1']:.3f} "
          f"R2 {o['r2']:.3f} (published lite: MAE {PUBLISHED_LITE_NOVARTIS['mae']}, RMSE {PUBLISHED_LITE_NOVARTIS['rmse']})")
    for g, m in report["by_site_type"].items():
        print(f"  {g}: n={m['n']} MAE {m['mae']:.3f} RMSE {m['rmse']:.3f} bias {m['bias']:+.3f}")
    print(f"context: ChemAxon MAE {report['context']['marvin_mae_vs_measured']:.3f}, "
          f"constant-mean MAE {report['context']['constant_mean_mae']:.3f}")
    if "overlap_with_training" in report:
        print(f"overlap with shipped training file: {report['overlap_with_training']}")
    print(f"max-mae {args.max_mae}")
    print("PKA_NOVARTIS_VERDICT:", report["verdict"])
    return 0 if report["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
