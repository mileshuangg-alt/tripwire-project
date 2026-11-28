"""The 15-drug panel: names, identity records and the structures fed to the models.

Source structures are the PubChem records in the identity table. Itraconazole is represented as an
equal-weight average over its four cis-dioxolane stereoisomers (session-1 decision); every other
drug is a single structure. Nothing is standardised: SMILES are used as given.
"""
import csv

from . import config

PANEL_ORDER = [
    "fluvoxamine", "fluoxetine", "paroxetine", "mirabegron", "clarithromycin", "itraconazole",
    "erythromycin", "verapamil", "fluconazole", "rifampin", "carbamazepine", "phenytoin",
    "ritonavir", "levetiracetam", "pregabalin",
]


def load_panel(table=config.PANEL_TABLE, isomers=config.ITRACONAZOLE_ISOMERS) -> dict:
    with open(table, newline="") as handle:
        rows = {r["panel_name"]: r for r in csv.DictReader(handle)}
    missing = [n for n in PANEL_ORDER if n not in rows]
    if missing:
        raise ValueError(f"Panel table lacks: {missing}")
    with open(isomers, newline="") as handle:
        iso_rows = list(csv.DictReader(handle))
    if len(iso_rows) != 4:
        raise ValueError(f"Expected 4 itraconazole isomers, found {len(iso_rows)}.")
    panel = {}
    for name in PANEL_ORDER:
        r = rows[name]
        if name == "itraconazole":
            weights = [float(x["mixture_weight"]) for x in iso_rows]
            if abs(sum(weights) - 1.0) > 1e-9:
                raise ValueError("Itraconazole isomer weights must sum to 1.")
            cyp = pxr = [x["smiles"] for x in iso_rows]
            representation = "mixture_average_4_cis_isomers"
        else:
            if not r["cyp_input_smiles"] or not r["pxr_input_smiles"]:
                raise ValueError(f"{name}: empty input SMILES.")
            cyp, pxr, weights = [r["cyp_input_smiles"]], [r["pxr_input_smiles"]], [1.0]
            representation = "single_structure"
        panel[name] = {
            "name": name,
            "display_name": name.capitalize(),
            "pubchem_cid": r["selected_cid"],
            "chemical_form": r["chemical_form"] or "parent",
            "stereo_status": (
                "mixture_of_four_cis_stereoisomers_equal_weight" if name == "itraconazole"
                else r["stereo_status"]
            ),
            "verification_status": r["verification_status"],
            "representation": representation,
            "cyp_smiles": cyp,
            "pxr_smiles": pxr,
            "weights": weights,
        }
    return panel


def public_panel(panel: dict) -> list:
    """Panel listing for the frontend: identity and form only (no model internals)."""
    return [
        {k: v[k] for k in ("name", "display_name", "pubchem_cid", "chemical_form", "stereo_status",
                           "verification_status", "representation")}
        for v in panel.values()
    ]
