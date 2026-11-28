"""Fetch and verify PubChem identity records for the 15-drug GUI panel (GUI identity step, 2026-11-26).

Source of record: PubChem (PUG REST). Nothing is taken from memory. Every value written
comes from a saved raw PubChem response in the output directory.

What it does:
  1. For each exact panel name, queries PubChem for matching CIDs (name -> CID list).
  2. For every candidate CID, fetches properties (IsomericSMILES, CanonicalSMILES, InChIKey,
     MolecularFormula, Title) and synonyms. Raw responses are saved under raw/.
  3. Verifies each candidate with RDKit: the isomeric SMILES parses, its standard InChIKey
     equals the PubChem InChIKey, fragment count (salt versus parent), stereo presence,
     and whether the panel name appears in the PubChem Title or synonyms.
  4. Writes one row per candidate (panel_identity_candidates.csv) and one row per panel name
     (panel_identity.csv). A name is auto-selected ONLY if exactly one candidate is a
     single-fragment record whose Title equals the name (case-insensitive) and whose RDKit check
     passes. Otherwise the row is marked needs_review and no CID is chosen.
  5. Writes SHA256SUMS over every output file and run_manifest.json.

It never edits a source file, never reads a model, split or threshold, and never runs training
or inference. Network failures are recorded as fetch_error; nothing is filled in by guess.

Usage (run by the project owner; --out-dir must NOT already exist):
    <tripwire_cyp002 python> -I analysis/gui_panel_identity_20261126/fetch_pubchem_panel.py \
        --out-dir analysis/gui_panel_identity_20261126/output
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

PANEL_NAMES = [
    "fluvoxamine", "fluoxetine", "paroxetine", "mirabegron", "clarithromycin",
    "itraconazole", "erythromycin", "verapamil", "fluconazole", "rifampin",
    "carbamazepine", "phenytoin", "ritonavir", "levetiracetam", "pregabalin",
]

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPERTIES = "SMILES,ConnectivitySMILES,InChIKey,MolecularFormula,Title"
REQUEST_PAUSE_S = 0.25  # PubChem asks for <= 5 requests per second; this stays well below.
TIMEOUT_S = 30
USER_AGENT = "tripwire-gui-identity-check/1.0"

CANDIDATE_FIELDS = [
    "panel_name", "cid", "pubchem_title", "molecular_formula", "isomeric_smiles",
    "canonical_smiles", "pubchem_inchikey", "fragment_count", "has_stereo_marks",
    "rdkit_parse_ok", "rdkit_inchikey", "inchikey_match", "name_in_title",
    "name_in_synonyms", "candidate_status", "fetch_status", "raw_file",
]
PANEL_FIELDS = [
    "panel_name", "candidate_cid_count", "selected_cid", "selected_title", "selected_isomeric_smiles",
    "selected_canonical_smiles", "selected_inchikey", "selected_formula", "chemical_form",
    "stereo_status", "verification_status", "review_note", "source",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_json(url: str, raw_path: Path) -> tuple[str, dict | None]:
    """Return (status, parsed JSON). Saves the raw body (or the error body) to raw_path."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    time.sleep(REQUEST_PAUSE_S)
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT_S) as response:
            body = response.read()
        raw_path.write_bytes(body)
        return "ok", json.loads(body.decode("utf-8"))
    except urllib.error.HTTPError as exc:
        body = exc.read() or b""
        raw_path.write_bytes(body)
        # PubChem returns HTTP 404 with a Fault body when a name has no record.
        return f"http_{exc.code}", None
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
        raw_path.write_text(f"fetch_error: {exc!r}\n", encoding="utf-8")
        return "fetch_error", None


def name_url(name: str) -> str:
    return f"{BASE}/compound/name/{urllib.parse.quote(name)}/cids/JSON"


def props_url(cid: int) -> str:
    return f"{BASE}/compound/cid/{cid}/property/{PROPERTIES}/JSON"


def synonyms_url(cid: int) -> str:
    return f"{BASE}/compound/cid/{cid}/synonyms/JSON"


def verify_with_rdkit(isomeric_smiles: str, pubchem_inchikey: str):
    """Return (parse_ok, rdkit_inchikey, inchikey_match). Uses RDKit only; no other chemistry."""
    from rdkit import Chem  # imported here so the fetch step runs without RDKit

    mol = Chem.MolFromSmiles(isomeric_smiles) if isomeric_smiles else None
    if mol is None:
        return False, "", False
    rdkit_key = Chem.MolToInchiKey(mol)
    return True, rdkit_key, bool(pubchem_inchikey) and rdkit_key == pubchem_inchikey


def write_csv(path: Path, fields: list, rows: list) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args(argv)

    out_dir: Path = args.out_dir
    if out_dir.exists():
        print(f"ERROR: --out-dir already exists: {out_dir}. Choose a new directory.", file=sys.stderr)
        return 2
    raw_dir = out_dir / "raw"
    raw_dir.mkdir(parents=True)

    started = datetime.now(timezone.utc).isoformat()
    candidate_rows: list[dict] = []
    panel_rows: list[dict] = []

    for name in PANEL_NAMES:
        slug = name.lower()
        status, data = get_json(name_url(name), raw_dir / f"{slug}__name_cids.json")
        cids = []
        if status == "ok" and data:
            cids = data.get("IdentifierList", {}).get("CID", []) or []

        name_candidates = []
        for cid in cids:
            pstatus, pdata = get_json(props_url(cid), raw_dir / f"{slug}__cid{cid}__props.json")
            props = {}
            if pstatus == "ok" and pdata:
                table = pdata.get("PropertyTable", {}).get("Properties", [])
                props = table[0] if table else {}
            sstatus, sdata = get_json(synonyms_url(cid), raw_dir / f"{slug}__cid{cid}__synonyms.json")
            synonyms = []
            if sstatus == "ok" and sdata:
                info = sdata.get("InformationList", {}).get("Information", [])
                synonyms = info[0].get("Synonym", []) if info else []

            # Current PubChem keys: "SMILES" (isomeric, stereo kept) and "ConnectivitySMILES" (no stereo).
            iso = props.get("SMILES", "")
            canon = props.get("ConnectivitySMILES", "")
            pkey = props.get("InChIKey", "")
            title = props.get("Title", "")
            parse_ok, rdkit_key, key_match = verify_with_rdkit(iso, pkey) if iso else (False, "", False)
            fragment_count = canon.count(".") + 1 if canon else 0
            name_in_title = title.strip().lower() == name
            name_in_synonyms = any(s.strip().lower() == name for s in synonyms)

            name_candidates.append({
                "panel_name": name, "cid": cid, "pubchem_title": title,
                "molecular_formula": props.get("MolecularFormula", ""),
                "isomeric_smiles": iso, "canonical_smiles": canon, "pubchem_inchikey": pkey,
                "fragment_count": fragment_count,
                "has_stereo_marks": any(ch in iso for ch in "@/\\") if iso else False,
                "rdkit_parse_ok": parse_ok, "rdkit_inchikey": rdkit_key,
                "inchikey_match": key_match, "name_in_title": name_in_title,
                "name_in_synonyms": name_in_synonyms,
                "fetch_status": f"name:{status};props:{pstatus};synonyms:{sstatus}",
                "raw_file": f"raw/{slug}__cid{cid}__props.json",
            })

        # Auto-select only when exactly one candidate is unambiguous; otherwise leave for review.
        eligible = [
            c for c in name_candidates
            if c["name_in_title"] and c["fragment_count"] == 1
            and c["rdkit_parse_ok"] and c["inchikey_match"]
        ]
        if status != "ok" and not cids:
            verification = "fetch_error_or_not_found"
            note = f"PubChem name query status: {status}. No structure recorded."
            selected = None
        elif len(eligible) == 1:
            selected = eligible[0]
            verification = "auto_selected_single_candidate_passed_checks"
            note = "Exactly one single-fragment candidate with matching title and InChIKey."
        else:
            selected = None
            verification = "needs_review"
            note = (f"{len(eligible)} candidates passed all automatic checks; "
                    "no CID selected. Salt, stereo or duplicate-record decision required.")

        for c in name_candidates:
            c["candidate_status"] = (
                "eligible" if c in eligible else "not_eligible_see_checks"
            )
        candidate_rows.extend(name_candidates)

        panel_rows.append({
            "panel_name": name,
            "candidate_cid_count": len(cids),
            "selected_cid": selected["cid"] if selected else "",
            "selected_title": selected["pubchem_title"] if selected else "",
            "selected_isomeric_smiles": selected["isomeric_smiles"] if selected else "",
            "selected_canonical_smiles": selected["canonical_smiles"] if selected else "",
            "selected_inchikey": selected["pubchem_inchikey"] if selected else "",
            "selected_formula": selected["molecular_formula"] if selected else "",
            "chemical_form": "parent_single_fragment" if selected else "",
            "stereo_status": (
                "stereo_marked_in_pubchem_isomeric_smiles" if selected and selected["has_stereo_marks"]
                else ("no_stereo_marks_in_pubchem_isomeric_smiles" if selected else "")
            ),
            "verification_status": verification,
            "review_note": note,
            "source": "PubChem PUG REST (name->CID, CID->properties, CID->synonyms); raw JSON under raw/",
        })

    write_csv(out_dir / "panel_identity_candidates.csv", CANDIDATE_FIELDS, candidate_rows)
    write_csv(out_dir / "panel_identity.csv", PANEL_FIELDS, panel_rows)

    # Duplicate check across selected structures (connectivity-layer InChIKey prefix).
    selected_keys = [r["selected_inchikey"] for r in panel_rows if r["selected_inchikey"]]
    dup_prefixes = sorted({k[:14] for k in selected_keys if selected_keys.count(k) > 1 or
                           sum(1 for other in selected_keys if other[:14] == k[:14]) > 1})

    manifest = {
        "started_utc": started,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "source_of_record": "PubChem PUG REST",
        "panel_names": PANEL_NAMES,
        "names_with_auto_selection": sum(1 for r in panel_rows if r["selected_cid"]),
        "names_needing_review": [r["panel_name"] for r in panel_rows if r["verification_status"] == "needs_review"],
        "names_fetch_error_or_not_found": [r["panel_name"] for r in panel_rows
                                           if r["verification_status"] == "fetch_error_or_not_found"],
        "duplicate_connectivity_prefixes_among_selected": dup_prefixes,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
    }
    (out_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    files = sorted(p for p in out_dir.rglob("*") if p.is_file())
    lines = [f"{sha256_file(p)}  {p.relative_to(out_dir).as_posix()}" for p in files]
    (out_dir / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"Wrote {len(panel_rows)} panel rows and {len(candidate_rows)} candidate rows to {out_dir}")
    print(f"Auto-selected: {manifest['names_with_auto_selection']} / {len(PANEL_NAMES)}")
    print(f"Needs review: {manifest['names_needing_review']}")
    print(f"Fetch error or not found: {manifest['names_fetch_error_or_not_found']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
