"""MAGMA's P column is the complete testing family, in source order."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/stage07/add_magma_fdr.py"


class GeneFDR(unittest.TestCase):
    def run_table(self, data, valid):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "genes.out"
            dest = Path(tmp) / "fdr.tsv"
            source.write_text(data)
            proc = subprocess.run([sys.executable, SCRIPT, "--genes-out", source, "--out-tsv", dest],
                                  capture_output=True, text=True)
            if valid:
                self.assertEqual(proc.returncode, 0, proc.stderr)
                with dest.open() as handle:
                    return list(csv.DictReader(handle, delimiter="\t"))
            self.assertNotEqual(proc.returncode, 0, data)
            self.assertFalse(dest.exists())

    def test_bad_p_never_enters_bh(self):
        for value in ("NaN", "NA", "broken", "Inf", "-0.1", "1.1", ""):
            with self.subTest(value=value):
                self.run_table(f"GENE P\na 0.9\nb {value}\nc 0.001\n", False)
        for data in ("GENE Z\na .01\n", "GENE P P\na .2 .1\n", "GENE P\na .01\na .5\n", ""):
            with self.subTest(data=data):
                self.run_table(data, False)

    def test_bh_preserves_decisions_near_cutoff(self):
        for p in (.049999999, .05, .050000001):
            rows = self.run_table(f"GENE P\na {p}\n", True)
            self.assertEqual(float(rows[0]["BH_FDR"]), p)

    def test_bh_order_ties_and_boundary(self):
        rows = self.run_table("# MAGMA\nGENE  P ZSTAT\na .9 1\nb .01 2\nc .01 3\nd 1 0\n", True)
        self.assertEqual([r["GENE"] for r in rows], ["a", "b", "c", "d"])
        self.assertEqual([float(r["BH_FDR"]) for r in rows], [1., .02, .02, 1.])
