"""Build the qHTS CYP-panel pretraining set (Tripwire-CYP-012, D036). Data preparation only.

Authorizes no training. Reads four PubChem qHTS assay files (AID 410 CYP1A2, 883 CYP2C9,
884 CYP3A4, 891 CYP2D6) and the frozen OpenADMET files, and writes a prepared dataset, an
overlap table and a report into a NEW output directory.

Structure handling follows the frozen featurization path: the released SMILES string is parsed
by RDKit (as chemprop MoleculeDatapoint.from_smi does) with no further standardization; the
SMILES written is the PubChem string verbatim. Identity checks use InChIKey only:
  * full key (RDKit InChI of the parsed molecule) and the key of its largest fragment;
  * the connectivity block is the first 14 characters of the InChIKey.
A qHTS compound is REMOVED when the connectivity block of its full structure or of its largest
fragment equals the connectivity block (full or largest fragment) of any compound in the
OpenADMET training file (train + validation + the 736 internal test; the frozen split file
assigns them) or the 750-compound blinded challenge set.
Analog-cluster near-neighbors are FLAGGED, not removed: Morgan radius 2, 2048 bits Tanimoto
>= 0.70 to any reference compound (the frozen cluster-split method, Butina at 0.70).

Labels, one task per assay, never mixed into the curated pIC50 labels: for each (assay,
compound) the definitive outcomes Active and Inactive are used; Inconclusive records are ignored
when a definitive record exists; a compound with both Active and Inactive records in one assay is
a conflict and gets no label for that assay. Active compounds also carry pAC50.
Raw outcome counts are reported so a different label definition can be chosen without
re-downloading. No curated pIC50 label value is read into any computation.

With --emit-floors the prepared set is written as version v2: every v1 column unchanged and in the
same order, plus one per-isoform column {iso}_floor_pAC50 for the censored-regression arm (D036
design choices, 2026-12-08). The floor of an Inactive record is 6 - log10(C_max in uM), C_max the
highest concentration with a reported "Activity at ..." value; a compound's floor is the lowest
floor over its Inactive records in that assay (the highest tested concentration). Only compounds
labeled Inactive carry a floor; a compound with no concentration values gets none (its censored
term is masked downstream).
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
import math
import platform
import re
import sys
from pathlib import Path

ASSAYS = {  # AID -> (isoform column name, source file member)
    410: "CYP1A2",
    883: "CYP2C9",
    884: "CYP3A4",
    891: "CYP2D6",
}
TANIMOTO_FLAG = 0.70
MORGAN_RADIUS, MORGAN_BITS = 2, 2048
OUTCOMES = ("Active", "Inactive", "Inconclusive")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_assay_gz(path):
    """Return data rows (dicts) of a PubChem assay CSV (gzip). Metadata rows are skipped."""
    with gzip.open(path, "rt", newline="") as f:
        return _data_rows(csv.reader(f))


def _data_rows(reader):
    rows = iter(reader)
    header = next(rows)
    out = []
    for r in rows:
        if not r or not r[0].isdigit():
            continue  # RESULT_TYPE / RESULT_DESCR / RESULT_UNIT / ... metadata rows
        out.append(dict(zip(header, r)))
    return out


def potency_pac50(aid, row):
    """pAC50 (molar) of one record, or None. AID 410 reports log10 AC50 (M); the others Potency (uM)."""
    import math
    try:
        if aid == 410:
            v = row.get("Log of AC50", "")
            return -float(v) if v != "" else None
        v = row.get("Potency", "")
        if v == "" or float(v) <= 0:
            return None
        return 6.0 - math.log10(float(v))
    except ValueError:
        return None


def structure_keys(smiles):
    """(full_key, largest_fragment_key) InChIKeys of a SMILES string, or None if it does not parse."""
    from rdkit import Chem
    from rdkit.Chem import inchi
    from rdkit.Chem.MolStandardize import rdMolStandardize
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    full = inchi.MolToInchiKey(mol)
    lf = rdMolStandardize.LargestFragmentChooser().choose(mol)
    lfk = inchi.MolToInchiKey(lf)
    if not full or not lfk:
        return None
    return full, lfk


def block(key):
    return key[:14]


def aggregate_labels(records):
    """records: list of (outcome, pac50|None). Return (label|None, status, pac50|None)."""
    outs = {o for o, _ in records}
    has_a, has_i = "Active" in outs, "Inactive" in outs
    if has_a and has_i:
        return None, "conflict", None
    if has_a:
        vals = sorted(p for o, p in records if o == "Active" and p is not None)
        p = vals[len(vals) // 2] if len(vals) % 2 else (sum(vals[len(vals)//2 - 1:len(vals)//2 + 1]) / 2 if vals else None)
        return 1, "active", p
    if has_i:
        return 0, "inactive", None
    return None, "inconclusive_only", None

_CONC_COLUMN = re.compile(r"^Activity at ([0-9.]+)\s*(nM|uM|mM)$")
_TO_MICROMOLAR = {"nM": 1e-3, "uM": 1.0, "mM": 1e3}


def concentration_columns(header):
    """[(concentration in uM, column name)] for the 'Activity at X unit' columns, ascending."""
    out = []
    for name in header:
        m = _CONC_COLUMN.match(name)
        if m:
            out.append((float(m.group(1)) * _TO_MICROMOLAR[m.group(2)], name))
    return sorted(out)


def record_floor_pac50(row, conc_columns):
    """6 - log10(highest concentration (uM) with a reported value), or None if no value is reported."""
    reported = [c for c, name in conc_columns if str(row.get(name, "")).strip() != ""]
    return 6.0 - math.log10(max(reported)) if reported else None


def aggregate_floor(records):
    """records: list of (outcome, floor|None). Lowest floor over Inactive records (the tightest valid
    upper bound on pAC50), or None when no Inactive record has one."""
    floors = [f for o, f in records if o == "Inactive" and f is not None]
    return min(floors) if floors else None


def morgan_fp(smiles):
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    mol = Chem.MolFromSmiles(smiles)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_BITS)
    return gen.GetFingerprint(mol)


def build(args):
    from rdkit import DataStructs
    emit_floors = bool(getattr(args, "emit_floors", False))
    out = Path(args.out_dir)
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"output directory {out} exists and is not empty")
    out.mkdir(parents=True, exist_ok=True)

    # ---- reference (protected-or-development) compounds ----
    train = list(csv.DictReader(open(args.train_csv, newline="")))
    blind = list(csv.DictReader(open(args.blind_csv, newline="")))
    split = {r["Molecule_Name"]: r["split"] for r in csv.DictReader(open(args.split_csv, newline=""))}
    cluster = {r["Molecule_Name"]: r["cluster_id"] for r in csv.DictReader(open(args.split_csv, newline=""))}
    refs = []  # (name, set, smiles)
    for r in train:
        s = split[r["Molecule_Name"]]
        refs.append((r["Molecule_Name"], "internal_test" if s == "test" else "train_val", r["SMILES"]))
    for r in blind:
        refs.append((r["Molecule_Name"], "challenge_blinded", r["SMILES"]))
    ref_block_index = collections.defaultdict(list)  # connectivity block -> [(name,set)]
    ref_fps, ref_meta = [], []
    for name, rset, smi in refs:
        k = structure_keys(smi)
        if k is None:
            raise SystemExit(f"reference structure does not parse: {name}")
        for b in {block(k[0]), block(k[1])}:
            ref_block_index[b].append((name, rset))
        ref_fps.append(morgan_fp(smi))
        ref_meta.append((name, rset))
    ref_counts = collections.Counter(s for _, s, _ in refs)

    # ---- qHTS records ----
    file_hashes, raw_counts, per_assay_records = {}, {}, {}
    conc_cols = {}
    for aid in ASSAYS:
        p = Path(args.raw_dir) / f"aid_{aid}" / f"{aid}.csv.gz"
        file_hashes[str(p)] = sha256_file(p)
        rows = read_assay_gz(p)
        raw_counts[aid] = {"data_rows": len(rows),
                           "outcomes": dict(collections.Counter(r["PUBCHEM_ACTIVITY_OUTCOME"] for r in rows))}
        per_assay_records[aid] = rows
        conc_cols[aid] = concentration_columns(rows[0].keys()) if rows else []

    compounds = {}   # full_key -> dict
    dropped = []     # (aid, sid, reason, smiles)
    for aid, rows in per_assay_records.items():
        for r in rows:
            smi = r["PUBCHEM_EXT_DATASOURCE_SMILES"].strip()
            if not smi:
                dropped.append((aid, r["PUBCHEM_SID"], "empty_smiles", smi)); continue
            k = structure_keys(smi)
            if k is None:
                dropped.append((aid, r["PUBCHEM_SID"], "rdkit_parse_failure", smi)); continue
            c = compounds.setdefault(k[0], {"full_key": k[0], "lf_key": k[1], "smiles": set(), "sids": set(),
                                            "cids": set(), "records": {a: [] for a in ASSAYS},
                                            "floors": {a: [] for a in ASSAYS}})
            c["smiles"].add(smi); c["sids"].add(r["PUBCHEM_SID"]); c["cids"].add(r["PUBCHEM_CID"])
            outcome = r["PUBCHEM_ACTIVITY_OUTCOME"]
            c["records"][aid].append((outcome, potency_pac50(aid, r)))
            c["floors"][aid].append((outcome, record_floor_pac50(r, conc_cols[aid])))

    # ---- dedup against protected / development compounds ----
    overlaps, kept = [], []
    for fk, c in compounds.items():
        hits = {}
        for b, kind in ((block(c["full_key"]), "full"), (block(c["lf_key"]), "largest_fragment")):
            for name, rset in ref_block_index.get(b, ()):
                hits.setdefault((name, rset), set()).add(kind)
        if hits:
            overlaps.append({"qhts_full_inchikey": fk, "qhts_cids": ";".join(sorted(c["cids"])),
                             "qhts_smiles": sorted(c["smiles"])[0],
                             "matched_sets": ";".join(sorted({s for _, s in hits})),
                             "matched_references": ";".join(f"{n}({s})" for (n, s) in sorted(hits)),
                             "match_basis": ";".join(sorted({m for v in hits.values() for m in v})),
                             "assays_present": ";".join(str(a) for a in ASSAYS if c["records"][a])})
        else:
            kept.append(c)

    # ---- labels, near-neighbor flags ----
    rows_out, label_status = [], {a: collections.Counter() for a in ASSAYS}
    floor_counts = {a: collections.Counter() for a in ASSAYS}
    for c in kept:
        smi = sorted(c["smiles"])[0]
        row = {"qhts_id": "QHTS-" + block(c["full_key"]) + "-" + c["full_key"][14:], "smiles": smi,
               "inchikey": c["full_key"], "n_pubchem_cids": len(c["cids"])}
        any_label = False
        for aid, iso in ASSAYS.items():
            recs = c["records"][aid]
            if not recs:
                row[f"{iso}_outcome"], row[f"{iso}_pAC50"], row[f"{iso}_floor_pAC50"] = "", "", ""
                label_status[aid]["not_tested"] += 1; continue
            lab, status, pac = aggregate_labels(recs)
            label_status[aid][status] += 1
            row[f"{iso}_outcome"] = "" if lab is None else lab
            row[f"{iso}_pAC50"] = "" if pac is None else f"{pac:.6f}"
            floor = aggregate_floor(c["floors"][aid]) if lab == 0 else None
            row[f"{iso}_floor_pAC50"] = "" if floor is None else f"{floor:.6f}"
            if lab == 0:
                floor_counts[aid]["floor" if floor is not None else "no_concentration_values"] += 1
            any_label |= lab is not None
        row["_any_label"] = any_label
        rows_out.append(row)
    no_label = [r for r in rows_out if not r["_any_label"]]
    rows_out = [r for r in rows_out if r["_any_label"]]
    rows_out.sort(key=lambda r: r["inchikey"])
    nn_summary = collections.Counter()
    for r in rows_out:
        fp = morgan_fp(r["smiles"])
        sims = DataStructs.BulkTanimotoSimilarity(fp, ref_fps)
        j = max(range(len(sims)), key=sims.__getitem__)
        r["nn_max_tanimoto"] = f"{sims[j]:.4f}"
        r["nn_reference"], r["nn_reference_set"] = ref_meta[j]
        r["nn_flag_ge_0p70"] = int(sims[j] >= TANIMOTO_FLAG)
        sets_hit = {ref_meta[i][1] for i, s in enumerate(sims) if s >= TANIMOTO_FLAG}
        r["nn_sets_ge_0p70"] = ";".join(sorted(sets_hit))
        for s in sets_hit:
            nn_summary[s] += 1
        nn_summary["any"] += int(bool(sets_hit))
        r.pop("_any_label")

    fields = ["qhts_id", "smiles", "inchikey", "n_pubchem_cids"] + \
             [f"{iso}_{k}" for iso in ASSAYS.values() for k in ("outcome", "pAC50")] + \
             ["nn_max_tanimoto", "nn_reference", "nn_reference_set", "nn_flag_ge_0p70", "nn_sets_ge_0p70"]
    version = "v2" if emit_floors else "v1"
    if emit_floors:  # v1 columns first and unchanged; the floor columns are appended
        fields = fields + [f"{iso}_floor_pAC50" for iso in ASSAYS.values()]
    ds = out / f"qhts_pretrain_{version}.csv"
    with open(ds, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore"); w.writeheader(); w.writerows(rows_out)
    ov = out / f"dedup_overlaps_{version}.csv"
    with open(ov, "w", newline="") as f:
        cols = ["qhts_full_inchikey", "qhts_cids", "qhts_smiles", "matched_sets", "matched_references",
                "match_basis", "assays_present"]
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(sorted(overlaps, key=lambda o: o["qhts_full_inchikey"]))
    dr = out / f"dropped_records_{version}.csv"
    with open(dr, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aid", "sid", "reason", "smiles"]); w.writerows(dropped)

    labels_final = {iso: collections.Counter() for iso in ASSAYS.values()}
    for r in rows_out:
        for iso in ASSAYS.values():
            if r[f"{iso}_outcome"] != "":
                labels_final[iso][int(r[f"{iso}_outcome"])] += 1
    overlap_by_set = collections.Counter()
    for o in overlaps:
        for s in o["matched_sets"].split(";"):
            overlap_by_set[s] += 1
    report = {
        "schema": f"qhts-pretrain-prep-report-{version}",
        "branch_decision": "D036 (Tripwire-CYP-012)",
        "tools": {"python": platform.python_version(), "rdkit": __import__("rdkit").__version__},
        "inputs": {**file_hashes, args.train_csv: sha256_file(args.train_csv),
                   args.blind_csv: sha256_file(args.blind_csv), args.split_csv: sha256_file(args.split_csv)},
        "reference_counts": dict(ref_counts), "reference_total": len(refs),
        "raw_records_per_assay": raw_counts,
        "records_dropped": dict(collections.Counter(d[2] for d in dropped)),
        "records_dropped_per_assay": {str(a): dict(collections.Counter(d[2] for d in dropped if d[0] == a)) for a in ASSAYS},
        "unique_compounds_before_dedup": len(compounds),
        "removed_by_overlap_total": len(overlaps),
        "removed_by_overlap_per_set_(a compound can match several sets)": dict(overlap_by_set),
        "kept_after_dedup": len(kept),
        "kept_without_definitive_label_dropped": len(no_label),
        "final_compounds": len(rows_out),
        "label_status_per_assay_among_kept_compounds": {str(a): dict(v) for a, v in label_status.items()},
        "final_labels_per_assay_(0_inactive_1_active)": {iso: {str(k): v for k, v in c.items()} for iso, c in labels_final.items()},
        "final_labels_total": sum(sum(c.values()) for c in labels_final.values()),
        "near_neighbor_flag_tanimoto_ge_0p70_(count_of_final_compounds)": dict(nn_summary),
        "outputs": {str(ds): sha256_file(ds), str(ov): sha256_file(ov), str(dr): sha256_file(dr)},
    }
    if emit_floors:
        report["floors_per_assay_(inactive_labels_with_floor_or_without_concentration_values)"] = {
            str(a): dict(v) for a, v in floor_counts.items()}
        report["floor_value_counts_per_isoform_(pAC50_rounded_3dp)"] = {
            iso: {f"{v:.3f}": n for v, n in sorted(collections.Counter(
                round(float(r[f"{iso}_floor_pAC50"]), 3) for r in rows_out
                if r[f"{iso}_floor_pAC50"] != "").items())}
            for iso in ASSAYS.values()}
    with open(out / f"dedup_report_{version}.json", "w") as f:
        json.dump(report, f, indent=1, sort_keys=True)
    print(json.dumps(report, indent=1, sort_keys=True))
    # Final guards: no kept compound shares a connectivity block with any reference compound.
    for r in rows_out:
        k = structure_keys(r["smiles"])
        assert not ({block(k[0]), block(k[1])} & set(ref_block_index)), r["qhts_id"]
    return report


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--train-csv", required=True)
    p.add_argument("--blind-csv", required=True)
    p.add_argument("--split-csv", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--emit-floors", action="store_true",
                   help="write version v2: v1 columns unchanged plus per-isoform floor_pAC50 columns")
    build(p.parse_args(argv))


if __name__ == "__main__":
    main()
