"""Tests for build_qhts_pretrain_set.py (Tripwire-CYP-012, D036).

Each test is tied to a concrete failure risk: a qHTS compound that is a stereoisomer or a salt of a
protected or development compound surviving dedup (leakage into the 736 or 750); metadata rows
read as data; an Active/Inactive conflict or an Inconclusive record silently becoming a label;
wrong pAC50 units; an unparseable or empty SMILES entering the set; an output directory being
reused; a near-neighbor being dropped instead of flagged. Writing these tests is not a passing run.
"""
import csv
import gzip
import json
import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cyp/scripts"))
import build_qhts_pretrain_set as b  # noqa: E402

HEAD = ["PUBCHEM_RESULT_TAG", "PUBCHEM_SID", "PUBCHEM_CID", "PUBCHEM_EXT_DATASOURCE_SMILES",
        "PUBCHEM_ACTIVITY_OUTCOME", "Potency", "Log of AC50"]


def write_assay(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(HEAD)
        w.writerow(["RESULT_TYPE", "", "", "", "", "FLOAT", "FLOAT"])  # metadata rows must be skipped
        w.writerow(["RESULT_UNIT", "", "", "", "", "MICROMOLAR", "NONE"])
        for i, (sid, cid, smi, out, pot, lac) in enumerate(rows, start=1):
            w.writerow([i, sid, cid, smi, out, pot, lac])


class PrepTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        t = self.tmp
        # references: L-alanine (train), ethanol-like internal test member, benzene blind member
        with open(t / "train.csv", "w", newline="") as f:
            f.write("Molecule_Name,SMILES\nOCNT-1,C[C@H](N)C(=O)O\nOCNT-2,CCCCO\nOCNT-3,c1ccc2ccccc2c1\n")
        with open(t / "blind.csv", "w", newline="") as f:
            f.write("Molecule_Name,SMILES\nOCNT-9,CCCCCCCCCl\n")
        with open(t / "split.csv", "w", newline="") as f:
            f.write("Molecule_Name,cluster_id,split\nOCNT-1,1,train\nOCNT-2,2,test\nOCNT-3,3,validation\n")
        rows = {
            410: [("1", "11", "C[C@@H](N)C(=O)O", "Active", "", "-6.0"),         # D-alanine: stereoisomer of train
                  ("2", "12", "CCCCO.[Na+].[Cl-]", "Inactive", "", ""),           # salt form of internal test
                  ("3", "13", "CCCCCCCCCl", "Active", "", "-5.0"),                # blind set member
                  ("4", "14", "c1ccccc1O", "Active", "", "-5.5"),                 # novel
                  ("5", "15", "CCN(CC)CC", "Inconclusive", "", "")],              # novel, inconclusive only
            883: [("6", "14", "c1ccccc1O", "Inactive", "", ""),                   # same compound, other assay
                  ("7", "16", "not_a_smiles(", "Active", "1.0", ""),              # unparseable
                  ("8", "17", "", "Active", "1.0", ""),                           # empty
                  ("9", "18", "CC(=O)OC1=CC=CC=C1C(=O)O", "Active", "10.0", ""),
                  ("10", "18", "CC(=O)OC1=CC=CC=C1C(=O)O", "Inactive", "", "")],  # conflict
            884: [("11", "19", "CCCCCC", "Active", "0.01", ""),                   # pAC50 = 6 - log10(0.01) = 8
                  ("12", "19", "CCCCCC", "Inconclusive", "", "")],                # ignored beside Active
            891: [("13", "14", "c1ccccc1O", "Inactive", "", "")],
        }
        for aid, r in rows.items():
            write_assay(t / "raw" / f"aid_{aid}" / f"{aid}.csv.gz", r)

    def run_build(self, out):
        args = type("A", (), dict(raw_dir=str(self.tmp / "raw"), train_csv=str(self.tmp / "train.csv"),
                                  blind_csv=str(self.tmp / "blind.csv"), split_csv=str(self.tmp / "split.csv"),
                                  out_dir=str(out)))()
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            return b.build(args)

    def test_dedup_label_and_flag_rules(self):
        out = self.tmp / "out"
        rep = self.run_build(out)
        ds = list(csv.DictReader(open(out / "qhts_pretrain_v1.csv")))
        smiles = {r["smiles"] for r in ds}
        # leakage risk: stereoisomer, salt form and blind-set member must be removed
        self.assertNotIn("C[C@@H](N)C(=O)O", smiles)
        self.assertNotIn("CCCCO.[Na+].[Cl-]", smiles)
        self.assertNotIn("CCCCCCCCCl", smiles)
        ov = list(csv.DictReader(open(out / "dedup_overlaps_v1.csv")))
        self.assertEqual(len(ov), 3)
        self.assertEqual(rep["removed_by_overlap_total"], 3)
        sets = {s for o in ov for s in o["matched_sets"].split(";")}
        self.assertEqual(sets, {"train_val", "internal_test", "challenge_blinded"})
        # metadata rows not read as data; unparseable and empty SMILES dropped and recorded
        self.assertEqual(rep["raw_records_per_assay"][410]["data_rows"], 5)
        self.assertEqual(rep["records_dropped"], {"rdkit_parse_failure": 1, "empty_smiles": 1})
        # conflict -> no 883 label; inconclusive-only compound has no labels and is dropped
        self.assertNotIn("CCN(CC)CC", smiles)
        self.assertNotIn("CC(=O)OC1=CC=CC=C1C(=O)O", smiles)  # only label was a conflict
        by = {r["smiles"]: r for r in ds}
        phenol = by["c1ccccc1O"]
        self.assertEqual((phenol["CYP1A2_outcome"], phenol["CYP2C9_outcome"], phenol["CYP2D6_outcome"]), ("1", "0", "0"))
        self.assertEqual(phenol["CYP3A4_outcome"], "")  # not tested
        self.assertAlmostEqual(float(phenol["CYP1A2_pAC50"]), 5.5)  # AID 410: -log10 AC50 (M)
        hexane = by["CCCCCC"]
        self.assertEqual(hexane["CYP3A4_outcome"], "1")              # Inconclusive ignored beside Active
        self.assertAlmostEqual(float(hexane["CYP3A4_pAC50"]), 8.0)  # AID 884: 6 - log10(uM)
        self.assertEqual(rep["final_compounds"], 2)
        self.assertEqual(rep["label_status_per_assay_among_kept_compounds"]["883"].get("conflict"), 1)

    def test_near_neighbor_is_flagged_not_removed(self):
        out = self.tmp / "out2"
        # naphthalene analog (1-methylnaphthalene) is similar to the naphthalene reference; must stay
        write_assay(self.tmp / "raw" / "aid_410" / "410.csv.gz",
                    [("1", "11", "Cc1cccc2ccccc12", "Active", "", "-6.0")])
        self.run_build(out)
        r = [x for x in csv.DictReader(open(out / "qhts_pretrain_v1.csv")) if x["smiles"] == "Cc1cccc2ccccc12"]
        self.assertEqual(len(r), 1)
        self.assertEqual(r[0]["nn_reference"], "OCNT-3")
        self.assertEqual(r[0]["nn_reference_set"], "train_val")
        self.assertIn(r[0]["nn_flag_ge_0p70"], ("0", "1"))
        self.assertGreater(float(r[0]["nn_max_tanimoto"]), 0.3)

    def test_output_directory_not_reused(self):
        out = self.tmp / "out3"
        self.run_build(out)
        with self.assertRaises(SystemExit):
            self.run_build(out)

    def test_aggregate_labels(self):
        self.assertEqual(b.aggregate_labels([("Inactive", None)])[:2], (0, "inactive"))
        self.assertEqual(b.aggregate_labels([("Inconclusive", None)])[:2], (None, "inconclusive_only"))
        self.assertEqual(b.aggregate_labels([("Active", 6.0), ("Inactive", None)])[:2], (None, "conflict"))
        self.assertAlmostEqual(b.aggregate_labels([("Active", 6.0), ("Active", 8.0)])[2], 7.0)


CONC_HEAD = ["PUBCHEM_RESULT_TAG", "PUBCHEM_SID", "PUBCHEM_CID", "PUBCHEM_EXT_DATASOURCE_SMILES",
             "PUBCHEM_ACTIVITY_OUTCOME", "Potency", "Log of AC50",
             "Activity at 0.0007 uM", "Activity at 11.43 uM", "Activity at 25.56 uM", "Activity at 57.14 uM"]


def write_conc_assay(path, rows):
    """rows: (sid, cid, smiles, outcome, potency, logac50, a_low, a_11, a_25, a_57)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(CONC_HEAD)
        w.writerow(["RESULT_TYPE"] + [""] * (len(CONC_HEAD) - 1))
        for i, r in enumerate(rows, start=1):
            w.writerow([i, *r])


class FloorTests(unittest.TestCase):
    """v2 floor columns (D036 design choices, 2026-12-08). Risks: a floor taken from the wrong cell
    (empty cell read as tested), an unsafe merge across records (looser bound than the data support),
    a floor attached to an active or untested compound, a no-concentration record imputed instead
    of masked, and the v2 file changing any v1 column or its order."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        t = self.tmp
        with open(t / "train.csv", "w", newline="") as f:
            f.write("Molecule_Name,SMILES\nOCNT-1,C[C@H](N)C(=O)O\n")
        with open(t / "blind.csv", "w", newline="") as f:
            f.write("Molecule_Name,SMILES\nOCNT-9,CCCCCCCCCl\n")
        with open(t / "split.csv", "w", newline="") as f:
            f.write("Molecule_Name,cluster_id,split\nOCNT-1,1,train\n")
        phenol, toluene, benzaldehyde = "c1ccccc1O", "Cc1ccccc1", "O=Cc1ccccc1"
        rows410 = [
            # phenol: two Inactive records, tested to 57.14 and to 11.43 uM -> lowest floor = 57.14 uM floor
            ("1", "14", phenol, "Inactive", "", "", "1", "2", "3", "4"),
            ("2", "14", phenol, "Inactive", "", "", "1", "2", "", ""),
            # toluene: Inactive tested only to 11.43 uM (25.56 and 57.14 cells empty)
            ("3", "20", toluene, "Inactive", "", "", "1", "2", "", ""),
            # benzaldehyde: Active, no floor
            ("4", "21", benzaldehyde, "Active", "", "-5.5", "1", "2", "3", "4"),
        ]
        rows883 = [
            # toluene Inactive record with no concentration values at all -> label 0 but no floor
            ("5", "20", toluene, "Inactive", "", "", "", "", "", ""),
            # phenol Inactive tested to 25.56 only
            ("6", "14", phenol, "Inactive", "", "", "1", "2", "3", ""),
        ]
        write_conc_assay(t / "raw" / "aid_410" / "410.csv.gz", rows410)
        write_conc_assay(t / "raw" / "aid_883" / "883.csv.gz", rows883)
        for aid in (884, 891):
            write_conc_assay(t / "raw" / f"aid_{aid}" / f"{aid}.csv.gz", [])

    def run_build(self, out, emit):
        args = type("A", (), dict(raw_dir=str(self.tmp / "raw"), train_csv=str(self.tmp / "train.csv"),
                                  blind_csv=str(self.tmp / "blind.csv"), split_csv=str(self.tmp / "split.csv"),
                                  out_dir=str(out), emit_floors=emit))()
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            return b.build(args)

    def test_concentration_columns_parse_units_and_order(self):
        cols = b.concentration_columns(["x", "Activity at 0.057mM", "Activity at 18.291nM", "Activity at 2.286uM",
                                        "Activity at 1.5 uM", "Curve R2"])
        self.assertEqual([round(c, 6) for c, _ in cols], [0.018291, 1.5, 2.286, 57.0])

    def test_record_floor_uses_highest_reported_cell(self):
        cols = b.concentration_columns(CONC_HEAD)
        row = {"Activity at 0.0007 uM": "5", "Activity at 11.43 uM": "7", "Activity at 25.56 uM": "", "Activity at 57.14 uM": ""}
        self.assertAlmostEqual(b.record_floor_pac50(row, cols), 6 - __import__("math").log10(11.43))
        row["Activity at 57.14 uM"] = "9"   # an empty cell below it does not matter
        self.assertAlmostEqual(b.record_floor_pac50(row, cols), 6 - __import__("math").log10(57.14))
        self.assertAlmostEqual(b.record_floor_pac50(row, cols), 4.243, places=3)
        self.assertIsNone(b.record_floor_pac50({k: "" for k in row}, cols))

    def test_aggregate_floor_is_lowest_over_inactive_records(self):
        self.assertAlmostEqual(b.aggregate_floor([("Inactive", 4.94), ("Inactive", 4.24), ("Active", 3.0)]), 4.24)
        self.assertIsNone(b.aggregate_floor([("Active", 4.0), ("Inconclusive", 4.1)]))
        self.assertIsNone(b.aggregate_floor([("Inactive", None)]))

    def test_v2_adds_floor_columns_and_keeps_v1_columns_identical(self):
        self.run_build(self.tmp / "o1", False)
        self.run_build(self.tmp / "o2", True)
        r1 = list(csv.DictReader(open(self.tmp / "o1" / "qhts_pretrain_v1.csv")))
        h1 = open(self.tmp / "o1" / "qhts_pretrain_v1.csv").readline().strip().split(",")
        h2 = open(self.tmp / "o2" / "qhts_pretrain_v2.csv").readline().strip().split(",")
        r2 = list(csv.DictReader(open(self.tmp / "o2" / "qhts_pretrain_v2.csv")))
        self.assertEqual(h2[:len(h1)], h1)                                   # v1 columns first, unchanged order
        self.assertEqual(h2[len(h1):], [f"{i}_floor_pAC50" for i in ("CYP1A2", "CYP2C9", "CYP3A4", "CYP2D6")])
        self.assertEqual(len(r1), len(r2))
        for a, c in zip(r1, r2):
            self.assertEqual(a, {k: c[k] for k in h1})                      # every v1 value identical
        self.assertFalse((self.tmp / "o2" / "qhts_pretrain_v1.csv").exists())

    def test_floor_values_merge_and_masking(self):
        rep = self.run_build(self.tmp / "o", True)
        by = {r["smiles"]: r for r in csv.DictReader(open(self.tmp / "o" / "qhts_pretrain_v2.csv"))}
        import math
        ph, tol, ald = by["c1ccccc1O"], by["Cc1ccccc1"], by["O=Cc1ccccc1"]
        # phenol, AID 410: records tested to 57.14 and 11.43 uM -> the 57.14 uM floor (tightest bound)
        self.assertAlmostEqual(float(ph["CYP1A2_floor_pAC50"]), 6 - math.log10(57.14), places=5)
        # phenol, AID 883: one Inactive record tested to 25.56 uM
        self.assertAlmostEqual(float(ph["CYP2C9_floor_pAC50"]), 6 - math.log10(25.56), places=5)
        # toluene, AID 410: tested only to 11.43 uM
        self.assertAlmostEqual(float(tol["CYP1A2_floor_pAC50"]), 6 - math.log10(11.43), places=5)
        # toluene, AID 883: Inactive with no concentration values -> labeled 0, floor masked (empty), not imputed
        self.assertEqual((tol["CYP2C9_outcome"], tol["CYP2C9_floor_pAC50"]), ("0", ""))
        # active compound and untested isoform carry no floor
        self.assertEqual((ald["CYP1A2_outcome"], ald["CYP1A2_floor_pAC50"]), ("1", ""))
        self.assertEqual((ph["CYP3A4_outcome"], ph["CYP3A4_floor_pAC50"]), ("", ""))
        counts = rep["floors_per_assay_(inactive_labels_with_floor_or_without_concentration_values)"]
        self.assertEqual(counts["410"], {"floor": 2})
        self.assertEqual(counts["883"], {"floor": 1, "no_concentration_values": 1})
        # every floor sits on a labeled-0 cell
        for r in by.values():
            for iso in ("CYP1A2", "CYP2C9", "CYP3A4", "CYP2D6"):
                if r[f"{iso}_floor_pAC50"] != "":
                    self.assertEqual(r[f"{iso}_outcome"], "0")


if __name__ == "__main__":
    unittest.main()
