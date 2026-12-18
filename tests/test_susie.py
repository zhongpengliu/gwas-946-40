"""SuSiE input/export contract. Real PLINK (when installed), synthetic solver."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch, Mock

import numpy as np

from workflow.scripts.stage09 import run_susie_inf_psd as runner


class TestSuSieInputs(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.fam = self.root / "geno.fam"
        self.trait = self.root / "phenotype"
        self.fam.write_text("".join(f"fam I{i} 0 0 0 -9\n" for i in range(16)))
        self.trait.write_text("I15 NA\n" + "".join(f"I{i} {i}\n" for i in range(15)))

    def test_require_explicit_convergence(self):
        for flag in [False, "False", "0", np.nan, None, 2]:
            self.assertFalse(runner.explicit_convergence({"converged": flag}))
        for flag in [True, np.bool_(True), 1]:
            self.assertTrue(runner.explicit_convergence({"converged": flag}))

    def test_window_limits_preserve_dense_windows_and_reject_duplicate_names(self):
        windows = [dict(name=f"w{j}", chrom="1", start="10", end="8010") for j in range(12)]
        variants = {i: ("1", str(i), "A", "C") for i in range(10, 8010)}
        self.assertEqual(runner.window_workers(runner.index_windows(windows, variants), 926, 12), 1)
        self.assertEqual(runner.window_workers(runner.index_windows(windows, {}), 926, 12), 12)
        self.assertEqual(runner.window_workers(runner.index_windows(windows[:2], {}), 926, 12), 2)
        windows[1]["name"] = windows[0]["name"]
        with self.assertRaisesRegex(ValueError, "window name"):
            runner.index_windows(windows, {})

    def test_require_consistent_panel(self):
        panel = runner.phenotype_panel(self.fam, self.trait, 16)
        self.assertEqual(len(panel), 15)
        self.assertNotIn(("fam", "I15"), panel)
        original = self.trait.read_text()
        for bad in ["I0 1\n" + original, original.replace("I1 ", "I99 "),
                    original.replace("I1 1", "I1 NA"), original.replace("I2 2", "I2 inf")]:
            self.trait.write_text(bad)
            with self.assertRaises(ValueError):
                runner.phenotype_panel(self.fam, self.trait, 16)

    def test_match_both_alleles_coordinates_dosage_and_samples(self):
        gwas, raw = self.root / "gwas", self.root / "geno.raw"
        variants = {name: ("1", "20", "A", "G") for name in "abcde"}
        gwas.write_text("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\n"
                        "a\t1\t20\tA\tG\t2\t1\n"
                        "b\t1\t20\tA\tC\t2\t1\n"
                        "c\t1\t21\tA\tG\t2\t1\n"
                        "d\t1\t20\tNA\tG\t2\t1\n"
                        "e\t1\t20\tA\tG\t1\t1\n")
        stats = runner.index_gwas(gwas, variants)
        raw.write_text("FID IID PAT MAT SEX PHENOTYPE a_G b_A c_A d_G e_T\n"
                       "F I 0 0 0 -9 2 0 0 0 0\nF J 0 0 0 -9 0 2 2 2 2\n")
        _, z, snps, audit = runner.aligned_genotypes(raw, [("F", "I"), ("F", "J")], stats)
        self.assertEqual(z.tolist(), [-2])
        self.assertEqual(snps[0][1]["BETA"], -2)
        self.assertEqual(audit["excluded_snps"]["allele_mismatch"], 2)
        self.assertEqual(audit["excluded_snps"]["counted_allele_mismatch"], 1)
        self.assertEqual(audit["excluded_snps"]["coordinate_mismatch"], 1)
        with self.assertRaises(ValueError):
            runner.aligned_genotypes(raw, [("F", "I"), ("F", "K")], stats)

    @unittest.skipUnless(shutil.which("plink"), "PLINK 1.9 unavailable")
    def test_fresh_cached_corrupted_and_unconverged(self):
        d = self.root
        # Alternate homozygotes in PLINK's SNP-major BED format.
        (d / "geno.bed").write_bytes(bytes.fromhex("6c1b01 33333333 0f0f0f0f"))
        (d / "geno.bim").write_text("1 a 0 20 A C\n1 b 0 30 A G\n")
        (d / "qc").write_text('{"n_samples":16}')
        (d / "windows").write_text("name\tQTL_ID\tchrom\tstart\tend\nw\tq\t1\t20\t30\n")
        (d / "gwas").write_text("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\n"
                                "a\t1\t20\tC\tA\t2\t1\nb\t1\t30\tA\tG\t3\t1\n")
        argv = ["susie", "--bfile", str(d / "geno"), "--qc-json", str(d / "qc"),
                "--trait-file", str(self.trait), "--windows-tsv", str(d / "windows"),
                "--gwas-tsv", str(d / "gwas"), "--susie-dir", str(d), "--out-dir", str(d),
                "--plink", "plink"]
        # Spawned workers import their own copy of this test solver.
        (d / "susieinf").mkdir()
        (d / "susieinf/susieinf.py").write_text(
            "def susie(*args, **kwargs): return {'PIP': [[.7], [.3]], 'converged': True}\n"
            "def cred(*args, **kwargs): return [[1, 0], [1]]\n")
        solver = Mock()
        solver.susie.return_value = {"PIP": np.array([[.7], [.3]]), "converged": True}
        solver.cred.return_value = [[1, 0], [1]]
        pips = d / "susie_all_pips.tsv"
        cs = d / "susie_credible_sets.tsv"
        by_win = d / "by_window" / "w" / "snp_pip.tsv"
        with patch.dict(sys.modules, {"susieinf": solver}), patch.object(sys, "argv", argv), \
                patch.object(sys, "path", list(sys.path)):
            runner.main()
            self.assertEqual(solver.susie.call_args.args[2], 15)
            self.assertEqual(solver.susie.call_args.args[0].tolist(), [-2.0, 3.0])
            row = next(csv.DictReader(pips.read_text().splitlines(), delimiter="\t"))
            self.assertEqual((row["Effect_Allele"], row["BETA"], row["z"]), ("A", "-2.0", "-2"))
            before = pips.read_bytes(), cs.read_bytes()
            runner.main()
            self.assertEqual(solver.susie.call_count, 1)
            self.assertEqual(before, (pips.read_bytes(), cs.read_bytes()))
            original = (d / "windows").read_text()
            (d / "windows").write_text(original + "w2\tq2\t1\t20\t30\n")
            with patch.object(sys, "argv", argv + ["--workers", "2", "--out-dir", str(d / "two")]):
                runner.main()
            for name in (pips.name, cs.name):
                single = (d / name).read_text()
                expected = single + "".join(single.splitlines(True)[1:]).replace("w\tq\t", "w2\tq2\t")
                self.assertEqual((d / "two" / name).read_text(), expected)
            (d / "windows").write_text(original)
            solver.susie.reset_mock()
            by_win.write_text("corrupt\n")
            del solver.susie.return_value["converged"]
            runner.main()
            self.assertEqual(solver.susie.call_count, 2)
            self.assertEqual(len(pips.read_text().splitlines()), 1)
            self.assertEqual(len(cs.read_text().splitlines()), 1)
            self.assertEqual(len(by_win.read_text().splitlines()), 3)
            meta = json.loads((d / "susie_summary.json").read_text())[0]
            self.assertEqual(meta["status"], "NOT_CONVERGED")
            with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 1, "", "I/O failure")):
                with self.assertRaises(RuntimeError):
                    runner.main()


if __name__ == "__main__":
    unittest.main()
