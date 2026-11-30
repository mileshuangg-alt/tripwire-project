"""Collect the 15-drug GUI panel predictions from the running live backend and save them.

Read-only client of http://127.0.0.1:8765 (/api/health, /api/panel, /api/predict). It changes no model,
checkpoint, threshold or backend code, and refuses to reuse an existing output directory.
Drugs are sent in pairs (the endpoint takes two different drugs); the 15th drug is paired a second time
with the first, so fluvoxamine is computed twice and the two results are compared (repeat check).
Conversions: IC50 (uM) = 10**(6 - pIC50); EC50 (uM) = 10**(6 - pEC50). The rule column uses the fixed
proposed rule, PXR 8.25 uM screen three-seed mean log2fc > 1; no threshold is tuned.
Usage: python -I collect_panel_predictions.py OUT_DIR
"""
import csv
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

REPO = Path("/Users/mileshuang/Desktop/tripwire-project")
sys.path.insert(0, str(REPO))
from gui_backend import config, panel as panel_mod  # noqa: E402

URL = "http://127.0.0.1:8765"
THRESHOLD = 1.0


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def get(path):
    with urllib.request.urlopen(URL + path, timeout=30) as r:
        return json.load(r)


def post(body):
    req = urllib.request.Request(URL + "/api/predict", data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=900) as r:
            return r.status, json.load(r)
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read() or b"{}")


def main(out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=False)
    health = get("/api/health")
    if not health["ready"]:
        raise SystemExit(f"backend not ready: {health}")
    (out / "health_before.json").write_text(json.dumps(health, indent=2, sort_keys=True))

    panel = panel_mod.load_panel()
    order = panel_mod.PANEL_ORDER
    structures = [{"drug": n, "pubchem_cid": panel[n]["pubchem_cid"], "representation": panel[n]["representation"],
                   "weights": panel[n]["weights"], "cyp_smiles": panel[n]["cyp_smiles"],
                   "pxr_smiles": panel[n]["pxr_smiles"]} for n in order]
    (out / "panel_structures.json").write_text(json.dumps(structures, indent=2))

    pairs = [(order[i], order[i + 1]) for i in range(0, 14, 2)] + [(order[14], order[0])]
    raw, results, failures = [], {}, []
    for a, b in pairs:
        status, body = post({"drug_a": a, "drug_b": b})
        raw.append({"pair": [a, b], "http_status": status, "response": body})
        if status != 200:
            failures.append({"pair": [a, b], "http_status": status, "response": body})
            continue
        for rep in body["drugs"]:
            results.setdefault(rep.get("name") or rep.get("drug"), []).append(rep)
    (out / "raw_responses.json").write_text(json.dumps(raw, indent=2))

    rows = []
    for n in order:
        reps = results.get(n)
        row = {"drug": n, "pubchem_cid": panel[n]["pubchem_cid"], "representation": panel[n]["representation"],
               "n_structures": len(panel[n]["weights"])}
        if not reps:
            row["status"] = "FAILED: no response"
            rows.append(row)
            continue
        r = reps[0]
        pot, scr = r["potency"], r["screen"]
        c3, px, sx = pot["CYP3A4"], pot["PXR"], scr["PXR_8p25uM"]
        row["status"] = "ok"
        row["CYP3A4_pIC50"] = c3.get("value") if c3.get("status") == "ok" else None
        row["PXR_pEC50"] = px.get("value") if px.get("status") == "ok" else None
        row["PXR_pEC50_aux_off"] = px.get("secondary_aux_off_value") if px.get("status") == "ok" else None
        row["CYP3A4_screen_log2fc"] = scr["CYP3A4"].get("value") if scr["CYP3A4"].get("status") == "ok" else None
        if sx.get("status") == "ok":
            for sid, v in sx["seeds"].items():
                row[f"PXR_screen_log2fc_seed{sid}"] = v
            row["PXR_screen_log2fc_mean3"] = sx["mean"]
        for k in ("CYP1A2", "CYP2C9", "CYP2D6"):
            row[f"{k}_pIC50"] = pot[k].get("value") if pot[k].get("status") == "ok" else None
        row["CYP3A4_IC50_uM"] = 10 ** (6 - row["CYP3A4_pIC50"]) if row["CYP3A4_pIC50"] is not None else None
        row["PXR_EC50_uM"] = 10 ** (6 - row["PXR_pEC50"]) if row["PXR_pEC50"] is not None else None
        m = row.get("PXR_screen_log2fc_mean3")
        row["rule_mean3_gt_1"] = None if m is None else bool(m > THRESHOLD)
        if len(reps) > 1:
            d = abs(reps[0]["potency"]["CYP3A4"]["value"] - reps[1]["potency"]["CYP3A4"]["value"])
            d2 = abs(reps[0]["screen"]["PXR_8p25uM"]["mean"] - reps[1]["screen"]["PXR_8p25uM"]["mean"])
            row["repeat_max_abs_diff_CYP3A4_pIC50_and_PXR_screen_mean"] = max(d, d2)
        rows.append(row)

    fields = []
    for row in rows:
        for k in row:
            if k not in fields:
                fields.append(k)
    with open(out / "panel_predictions.csv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    health_after = get("/api/health")
    prov = {
        "backend_url": URL, "threshold_rule": f"PXR 8.25 uM screen three-seed mean log2fc > {THRESHOLD}",
        "unit_conversion": "uM = 10**(6 - p-value)",
        "failures": failures,
        "groups_meta_before": {k: v["meta"] for k, v in health["groups"].items()},
        "groups_meta_after_equal": {k: v["meta"] for k, v in health["groups"].items()}
        == {k: v["meta"] for k, v in health_after["groups"].items()},
        "inputs_sha256": {
            "panel_identity_inputs.csv": sha(config.PANEL_TABLE),
            "itraconazole_cis_isomers.csv": sha(config.ITRACONAZOLE_ISOMERS),
            "gui_backend/panel.py": sha(REPO / "gui_backend/panel.py"),
            "gui_backend/report.py": sha(REPO / "gui_backend/report.py"),
            "gui_backend/config.py": sha(REPO / "gui_backend/config.py"),
            "cyp/scripts/screen_predict.py": sha(config.SCREEN["script"]),
        },
        "note": "Itraconazole values are the backend's equal-weight aggregate over four cis isomers; the endpoint does "
                "not expose per-isomer values.",
    }
    (out / "provenance.json").write_text(json.dumps(prov, indent=2, sort_keys=True))
    (out / "script.sha256").write_text(sha(__file__) + "\n")
    print(json.dumps({"rows": len(rows), "failures": len(failures), "out": str(out)}))


if __name__ == "__main__":
    main(sys.argv[1])
