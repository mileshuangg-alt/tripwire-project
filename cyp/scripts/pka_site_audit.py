"""Site-plausibility audit of the saved pkasolver-lite development outputs (Tripwire-CYP-016, D063).

Reads only the saved rows (`pka_coverage_rows.jsonl` written by pka_coverage.py with the protonated/deprotonated pair
per site). No model, no new inference, no PPB label, no sealed file. It checks SITE PLAUSIBILITY, not pKa accuracy and
not PPB benefit.

For each structure the two candidate features are selected exactly as defined in D063: the lowest pKa among sites
labelled acidic and the highest pKa among sites labelled basic. For each selected site the audit records the value,
the reaction-centre atom index in the pipeline's own molecule (atom-map number minus 1 in the saved mapped SMILES),
the centre atom's functional group, and three checks:

  pair_ok     the protonated and deprotonated molecules are the same graph (same atom maps, elements, bond connectivity, other
              atoms' charges and hydrogens); only the centre differs, by exactly one hydrogen and one unit of charge,
              protonated side higher; and the acid/base label agrees with the protonated centre charge (basic means
              the protonated centre is positive).
  group       a functional-group label for the centre atom in the protonated molecule (rule-based, RDKit only).
  status      "supported" (group known and the pKa inside that group's usual range), "doubtful_group" (a group that
              is not normally an acid or base at all in water, for example an amide NH or a carbonyl oxygen),
              "doubtful_value" (group plausible but the value outside its usual range) or "unclassified".

The usual ranges in GROUP_RANGES are screening windows chosen from general chemistry, written down here before the
audit is read; they are not fitted, they are not measured pKa, and a doubtful flag is a prompt for a human look, not
a verdict. A doubtful site is never replaced by the next value. A structure with no site of a kind has a missing value
for that column; no site is never turned into a number.

The report also counts, over all structures, how often an obvious carboxylic acid or aliphatic amine in the input
SMILES has no site of the matching group (a screen for missed sites; input groups are found with plain SMARTS).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

# (low, high) usual pKa window for the group as an acid or as a conjugate acid of a base, used only for screening
GROUP_RANGES = {
    ("acid", "carboxylic acid"): (2.0, 6.5),
    ("acid", "acylsulfonamide NH"): (2.0, 6.5),
    ("acid", "tetrazole NH"): (2.0, 6.5),
    ("acid", "sulfonic or phosphonic acid"): (-3.0, 3.0),
    ("acid", "phenol OH"): (6.0, 11.5),
    ("acid", "enol or vinylogous OH"): (4.0, 12.0),
    ("acid", "sulfonamide NH"): (6.0, 12.0),
    ("acid", "imide NH"): (5.0, 11.5),
    ("acid", "hydroxamic or N-OH"): (6.0, 12.0),
    ("acid", "boronic or B-OH"): (6.5, 11.0),
    ("base", "aliphatic amine"): (6.0, 11.5),
    ("base", "anilinic or heteroaryl-amine N"): (1.0, 6.0),
    ("base", "pyridine-type N"): (1.0, 7.0),
    ("base", "azole N (imidazole-type)"): (4.5, 8.5),
    ("base", "amidine or guanidine"): (9.0, 14.0),
}
# groups that are not normally acids/bases in water at all (any value is doubtful)
DOUBTFUL_GROUPS = {
    ("acid", "amide, urea or carbamate NH"), ("acid", "aliphatic alcohol OH"), ("acid", "azole NH (non-tetrazole)"),
    ("acid", "aryl amine NH"), ("acid", "amidine or guanidine NH"), ("acid", "aliphatic amine NH"),
    ("base", "amide N"), ("base", "O-protonation"), ("base", "other N"),
}
TAIL_BANDS = (">=99.9 below ceiling", ">=99.9 at ceiling")


# ------------------------------------------------------------------------------------------ pair and group logic
def mapped_mol(smiles: str):
    """Parse a mapped SMILES; return (mol, {atom_map_number: atom_index_in_this_mol})."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot parse {smiles!r}")
    return mol, {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms()}


def _atom_signature(mol, idx):
    a = mol.GetAtomWithIdx(idx)
    return a.GetSymbol(), a.GetFormalCharge(), a.GetTotalNumHs(), a.GetIsAromatic()


def _bond_set(mol):
    out = set()
    for b in mol.GetBonds():
        i, j = sorted((mol.GetAtomWithIdx(b.GetBeginAtomIdx()).GetAtomMapNum(),
                       mol.GetAtomWithIdx(b.GetEndAtomIdx()).GetAtomMapNum()))
        out.add((i, j))          # connectivity only: aromaticity perception can legitimately differ between the states
    return out


def pair_check(site: dict) -> dict:
    """The structural checks on one saved site. Returns {'ok': bool, 'problems': [...]}."""
    pr = site["pair"]
    problems = []
    try:
        p, pm = mapped_mol(pr["protonated_mapped"])
        d, dm = mapped_mol(pr["deprotonated_mapped"])
    except ValueError as exc:
        return {"ok": False, "problems": [str(exc)]}
    if set(pm) != set(dm):
        return {"ok": False, "problems": ["atom maps differ between the two states"]}
    c = pr["center"] + 1
    if c not in pm:
        return {"ok": False, "problems": ["reaction centre map number missing"]}
    for m in sorted(pm):
        sp, sd = _atom_signature(p, pm[m]), _atom_signature(d, dm[m])
        if m == c:
            if sp[0] != sd[0]:
                problems.append("centre element differs")
            if sp[1] - sd[1] != 1:
                problems.append(f"centre charge change {sp[1]} -> {sd[1]} is not one unit")
            if sp[2] - sd[2] != 1:
                problems.append(f"centre hydrogens {sp[2]} -> {sd[2]} do not drop by one")
        elif sp[:3] != sd[:3]:
            problems.append(f"atom map {m} differs besides the centre")
    if _bond_set(p) != _bond_set(d):
        problems.append("bond graph differs between the states")
    if (site["kind"] == "base") != (p.GetAtomWithIdx(pm[c]).GetFormalCharge() > 0):
        problems.append("acid/base label disagrees with the protonated centre charge")
    return {"ok": not problems, "problems": problems}


def classify_group(mol, idx: int, kind: str) -> str:
    """Functional-group label of the centre atom in the PROTONATED molecule (rule-based)."""
    a = mol.GetAtomWithIdx(idx)
    nbrs = list(a.GetNeighbors())
    sym = a.GetSymbol()

    def has_double_o(n):
        return any(x.GetSymbol() in ("O", "S") and mol.GetBondBetweenAtoms(n.GetIdx(), x.GetIdx()).GetBondTypeAsDouble() == 2.0
                   for x in n.GetNeighbors() if x.GetIdx() != idx)

    if kind == "acid":
        if sym == "O":
            for n in nbrs:
                if n.GetSymbol() == "C" and has_double_o(n):
                    others = [x for x in n.GetNeighbors() if x.GetIdx() != idx and
                              mol.GetBondBetweenAtoms(n.GetIdx(), x.GetIdx()).GetBondTypeAsDouble() == 1.0]
                    if all(x.GetSymbol() not in ("N", "O") for x in others):
                        return "carboxylic acid"
                    return "amide, urea or carbamate NH" if any(x.GetSymbol() == "N" for x in others) else "carboxylic acid"
                if n.GetSymbol() in ("S", "P") and has_double_o(n):
                    return "sulfonic or phosphonic acid"
                if n.GetSymbol() == "N":
                    return "hydroxamic or N-OH"
                if n.GetSymbol() == "B":
                    return "boronic or B-OH"
                if n.GetIsAromatic():
                    return "phenol OH"
                if n.GetSymbol() == "C" and any(mol.GetBondBetweenAtoms(n.GetIdx(), y.GetIdx()).GetBondTypeAsDouble() == 2.0
                                                for y in n.GetNeighbors() if y.GetIdx() != idx):
                    return "enol or vinylogous OH"
                if n.GetSymbol() == "C":
                    return "aliphatic alcohol OH"
            return "other"
        if sym == "N":
            for n in nbrs:
                if n.GetSymbol() == "S" and has_double_o(n):
                    return ("acylsulfonamide NH" if any(x.GetSymbol() == "C" and has_double_o(x) for x in nbrs)
                            else "sulfonamide NH")
            co = [n for n in nbrs if n.GetSymbol() == "C" and has_double_o(n)]
            if len(co) >= 2:
                return "imide NH"
            if co:
                return "amide, urea or carbamate NH"
            if a.GetIsAromatic():
                ring = next((r for r in mol.GetRingInfo().AtomRings() if idx in r), ())
                n_in_ring = sum(1 for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "N")
                return "tetrazole NH" if (len(ring) == 5 and n_in_ring == 4) else "azole NH (non-tetrazole)"
            if any(n.GetIsAromatic() for n in nbrs):
                return "aryl amine NH"                       # includes amino-azines; checked before amidine
            for n in nbrs:
                if n.GetSymbol() == "C" and sum(1 for x in n.GetNeighbors() if x.GetSymbol() == "N") >= 2:
                    return "amidine or guanidine NH"
            return "aliphatic amine NH"
        return "other"
    # base: the centre carries a positive charge in the protonated molecule
    if sym == "O":
        return "O-protonation"
    if sym != "N":
        return "other N"
    if a.GetIsAromatic():
        ring = next((r for r in mol.GetRingInfo().AtomRings() if idx in r), ())
        if len(ring) == 6:
            return "pyridine-type N"
        n_in_ring = sum(1 for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "N")
        return "azole N (imidazole-type)" if (len(ring) == 5 and n_in_ring >= 2) else "pyridine-type N"
    for n in nbrs:
        if n.GetSymbol() == "C" and any(x.GetSymbol() == "O" and mol.GetBondBetweenAtoms(n.GetIdx(), x.GetIdx()).GetBondTypeAsDouble() == 2.0
                                        for x in n.GetNeighbors()):
            return "amide N"
    if any(n.GetIsAromatic() for n in nbrs):
        return "anilinic or heteroaryl-amine N"              # includes amino-azines; checked before amidine
    for n in nbrs:
        if n.GetSymbol() == "C" and sum(1 for x in n.GetNeighbors() if x.GetSymbol() == "N") >= 2:
            return "amidine or guanidine"
    if all(n.GetSymbol() == "C" and not n.GetIsAromatic() for n in nbrs):
        return "aliphatic amine"
    return "other N"


def status_of(kind: str, group: str, pka: float) -> str:
    if (kind, group) in DOUBTFUL_GROUPS:
        return "doubtful_group"
    rng = GROUP_RANGES.get((kind, group))
    if rng is None:
        return "unclassified"
    return "supported" if rng[0] <= pka <= rng[1] else "doubtful_value"


def audit_site(site: dict) -> dict:
    pc = pair_check(site)
    pm_mol, pm = mapped_mol(site["pair"]["protonated_mapped"])
    idx = pm.get(site["pair"]["center"] + 1)
    group = classify_group(pm_mol, idx, site["kind"]) if idx is not None else "unknown"
    return {"kind": site["kind"], "pka": site["pka"], "pka_sd": site["pka_stddev"], "center": site["center"],
            "center_symbol": site["pair"]["center_symbol"], "group": group, "pair_ok": pc["ok"],
            "problems": pc["problems"], "status": status_of(site["kind"], group, site["pka"]),
            "frame_matches_input_elements": site["pair"].get("frame_matches_input_elements"),
            "protonated": site["pair"]["protonated_smiles"], "deprotonated": site["pair"]["deprotonated_smiles"]}


def select_sites(sites) -> dict:
    """D063 definition: lowest acidic pKa, highest basic pKa; None when the structure has no site of that kind."""
    acid = [s for s in sites if s["kind"] == "acid"]
    base = [s for s in sites if s["kind"] == "base"]
    return {"acid": min(acid, key=lambda s: s["pka"]) if acid else None,
            "base": max(base, key=lambda s: s["pka"]) if base else None}


def input_group_flags(smiles: str) -> dict:
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    cooh = Chem.MolFromSmarts("[CX3](=O)[OX2H1,OX1-]")
    amine = Chem.MolFromSmarts("[NX3;!$(N-[#6]=[O,S,N]);!$(N-a);!$(N-[S,P]=O);!$(N-N);!$(N-O);!$(N-C#N)]"
                               "([#6;X4;!$(C-[F,Cl,Br])])")
    return {"has_carboxylic_acid": mol.HasSubstructMatch(cooh), "has_aliphatic_amine": mol.HasSubstructMatch(amine)}


def summarize(records) -> dict:
    out = {"n": len(records), "selected": {"acid": Counter(), "base": Counter()}, "pair_not_ok": 0,
           "groups": {"acid": Counter(), "base": Counter()}, "missing": Counter(), "frame_mismatch_sites": 0,
           "missed_screen": Counter()}
    for r in records:
        for kind in ("acid", "base"):
            sel = r["selected"][kind]
            if sel is None:
                out["missing"][f"{kind}:{r['outcome']}"] += 1
                continue
            out["selected"][kind][sel["status"]] += 1
            out["groups"][kind][sel["group"]] += 1
            if not sel["pair_ok"]:
                out["pair_not_ok"] += 1
            if sel["frame_matches_input_elements"] is False:
                out["frame_mismatch_sites"] += 1
        flags = r["input_flags"]
        sites = r["all_site_groups"]
        if flags["has_carboxylic_acid"]:
            out["missed_screen"]["input_cooh"] += 1
            if ("acid", "carboxylic acid") not in sites:
                out["missed_screen"]["input_cooh_without_carboxylic_acid_site"] += 1
        if flags["has_aliphatic_amine"]:
            out["missed_screen"]["input_aliphatic_amine"] += 1
            if ("base", "aliphatic amine") not in sites:
                out["missed_screen"]["input_aliphatic_amine_without_amine_site"] += 1
    for k in ("selected", "groups"):
        out[k] = {kk: dict(v) for kk, v in out[k].items()}
    out["missing"], out["missed_screen"] = dict(out["missing"]), dict(out["missed_screen"])
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rows", required=True, help="pka_coverage_rows.jsonl that carries the pairs")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    rows_path = Path(args.rows)
    rows = [json.loads(line) for line in open(rows_path)]
    records = []
    for r in rows:
        sites = r["sites"]
        if sites and any("pair" not in s for s in sites):
            raise SystemExit("rows lack the saved pairs; this audit cannot trace sites from them")
        sel = select_sites(sites)
        audited = {k: (audit_site(v) if v is not None else None) for k, v in sel.items()}
        allg = set()
        for s in sites:
            pmol, pm = mapped_mol(s["pair"]["protonated_mapped"])
            allg.add((s["kind"], classify_group(pmol, pm[s["pair"]["center"] + 1], s["kind"])))
        records.append({"ik": r["ik"], "band": r["band"], "pb_band_only": r["band"], "outcome": r["outcome"],
                        "smiles": r["smiles"], "n_sites": len(sites), "selected": audited,
                        "input_flags": input_group_flags(r["smiles"]), "all_site_groups": allg})
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    summary = {"rows_sha256": hashlib.sha256(rows_path.read_bytes()).hexdigest(),
               "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               "ranges_note": "screening windows, not fitted, not measured pKa",
               "all": summarize(records),
               "by_band": {b: summarize([r for r in records if r["band"] == b]) for b in
                           sorted({r["band"] for r in records})}}
    (out / "site_audit_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True, default=list) + "\n")
    cols = ["ik", "band", "outcome", "n_sites", "kind", "pka", "pka_sd", "center", "center_symbol", "group", "status",
            "pair_ok", "frame_matches_input_elements", "protonated", "deprotonated", "problems"]
    with open(out / "selected_sites.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in records:
            for kind in ("acid", "base"):
                s = r["selected"][kind]
                if s is None:
                    w.writerow({"ik": r["ik"], "band": r["band"], "outcome": r["outcome"], "n_sites": r["n_sites"],
                                "kind": kind, "status": "missing"})
                else:
                    w.writerow({"ik": r["ik"], "band": r["band"], "outcome": r["outcome"], "n_sites": r["n_sites"],
                                **{c: s[c] for c in cols if c in s}, "problems": ";".join(s["problems"])})
    a = summary["all"]
    print("selected-site status, acid column:", a["selected"]["acid"])
    print("selected-site status, base column:", a["selected"]["base"])
    print("pair not ok:", a["pair_not_ok"], "frame mismatch sites:", a["frame_mismatch_sites"])
    print("missing:", a["missing"])
    print("missed-site screen:", a["missed_screen"])
    for k in ("acid", "base"):
        print(f"groups of the selected {k} site:", dict(sorted(a["groups"][k].items(), key=lambda kv: -kv[1])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
