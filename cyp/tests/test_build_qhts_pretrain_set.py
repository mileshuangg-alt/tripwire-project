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


if __name__ == "__main__":
    unittest.main()
