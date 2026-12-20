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
import yaml

from workflow.scripts.stage09 import run_susie_inf_psd as runner
from workflow.models import validate_models


class TestSuSieInputs(unittest.TestCase):
    def test_matched_inputs_need_gemma_and_explicit_wald_override(self):
        cfg = yaml.safe_load((Path(__file__).parents[1] / "config/config.yaml").read_text())
        fine = cfg["finemapping"]
        fine.pop("input_mode", None)
        validate_models(cfg)
        self.assertEqual(fine["input_mode"], "matched")
        fine["susie_source_model"] = "rmvp_mlm"
        with self.assertRaisesRegex(ValueError, "gemma_lmm"):
            validate_models(cfg)
        fine["input_mode"] = "wald"
        validate_models(cfg)
        fine["input_mode"] = "unknown"
        with self.assertRaisesRegex(ValueError, "input_mode"):
            validate_models(cfg)

    def test_invalid_scale_and_unrecognized_method_fail_before_computation(self):
        cfg = yaml.safe_load((Path(__file__).parents[1] / "config/config.yaml").read_text())
        for name, value in [("meansq", 0), ("meansq", -1), ("meansq", True),
                            ("meansq", np.inf), ("meansq", np.nan), ("method", "mle")]:
            trial = dict(cfg, finemapping=dict(cfg["finemapping"], **{name: value}))
            with self.assertRaisesRegex(ValueError, name):
                validate_models(trial)

    def test_z_ld_ratio_agrees_with_direct_solve_and_preserves_inputs(self):
        rng = np.random.default_rng(37)
        for n, m in [(10, 4), (5, 8)]:
            x = rng.normal(size=(n, m))
            x[:, -1] = x[:, 0]  # perfect LD, including a deliberately mismatched score
            y = rng.normal(size=n)
            z = x.T @ y / np.sqrt(n)
            meansq = np.mean(y**2)
            self.assertLessEqual(runner.z_ld_ratio(x, z, meansq), 1.)
            z[-1] += 5
            saved = x.copy(), z.copy()
            expected = z @ np.linalg.solve(x.T @ x + n * .01 * np.eye(m), z) / meansq
            self.assertGreater(expected, 1.)
            self.assertAlmostEqual(runner.z_ld_ratio(x, z, meansq), expected, places=10)
            np.testing.assert_array_equal(x, saved[0])
            np.testing.assert_array_equal(z, saved[1])

    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.fam = self.root / "geno.fam"
        self.trait = self.root / "trait.Height.txt"
        self.fam.write_text("".join(f"fam I{i} 0 0 0 -9\n" for i in range(16)))
        self.trait.write_text("I15 NA\n" + "".join(f"I{i} {i}\n" for i in range(15)))

    def test_require_explicit_convergence(self):
        for flag in [False, "False", "0", np.nan, None, 2]:
            self.assertFalse(runner.explicit_convergence({"converged": flag}))
        for flag in [True, np.bool_(True), 1]:
            self.assertTrue(runner.explicit_convergence({"converged": flag}))

    def test_fitted_window_records_scale_without_changing_solver_input(self):
        from types import SimpleNamespace
        args = SimpleNamespace(out_dir=str(self.root), plink="plink", bfile="x", min_maf=.01,
                               trait_file="trait.Height.txt", meansq=1., L=1, method="MLE", input_mode="wald",
                               coverage=.95, purity=.5)
        w = dict(name="w", QTL_ID="q", chrom=1, start=1, end=2)
        variants = {"a": ("1", "1", "A", "C", 3., 1.), "b": ("1", "2", "T", "G", -3., 1.)}
        solver = Mock()
        warning = "WARNING: sigma^2 and tau^2 update for iteration 0 failed to converge; keeping previous parameters"

        def estimate(*args, **kwargs):
            print(warning)
            return {"PIP": [[.8000000123], [.1999999877]], "converged": True, "sigmasq": .2, "tausq": .6}

        solver.susie.side_effect = estimate
        solver.cred.return_value = [[0, 1]]

        def plink(cmd, **kwargs):
            raw = Path(cmd[cmd.index("--out") + 1]).with_suffix(".raw")
            raw.write_text("FID IID PAT MAT SEX PHENOTYPE a_A b_T\nF I 0 0 0 0 2 2\nF J 0 0 0 0 0 0\n")
            return subprocess.CompletedProcess(cmd, 0)

        with patch.dict(sys.modules, {"susieinf": solver}), patch.object(subprocess, "run", plink):
            meta = runner.fit_window(w, variants, args=args, global_fp_parts={"sample_hash": "fixed"},
                                     non_miss_iids=[("F", "I"), ("F", "J")])
        with (self.root/"by_window/w/snp_pip.tsv").open() as f:
            row = next(csv.DictReader(f,delimiter="\t"))
            self.assertEqual(row["PIP"], "0.8")
            self.assertEqual(float(row["PIP_Full"]), .8000000123)
        self.assertAlmostEqual(meta["z_ld_ratio"], 900.)
        self.assertEqual(meta["phenotype_file"], "trait.Height.txt")
        self.assertEqual(meta["status"], "OK")
        self.assertEqual(meta["solver_warnings"], [warning])
        np.testing.assert_array_equal(solver.susie.call_args.args[0], [3, -3])
        np.testing.assert_array_equal(solver.susie.call_args.kwargs["LD"], np.ones((2, 2)))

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
        panel, values = runner.phenotype_panel(self.fam, self.trait, 16)
        self.assertTrue(np.isnan(values[-1]))
        self.assertEqual(values[0], 0.)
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
        x, z, snps, audit = runner.aligned_genotypes(raw, [("F", "J"), ("F", "I")], stats)
        np.testing.assert_array_equal(x[:,0], [-1., 1.])
        self.assertEqual(z.tolist(), [-2])
        self.assertEqual(snps[0][1]["BETA"], -2)
        self.assertEqual(audit["excluded_snps"]["allele_mismatch"], 2)
        self.assertEqual(audit["excluded_snps"]["counted_allele_mismatch"], 1)
        self.assertEqual(audit["excluded_snps"]["coordinate_mismatch"], 1)
        with self.assertRaises(ValueError):
            runner.aligned_genotypes(raw, [("F", "I"), ("F", "K")], stats)

    def test_default_matched_fit_records_actual_input_and_rejects_stale_cache(self):
        d = self.root
        (d / "geno.bim").write_text("1 a 0 20 A C\n1 b 0 30 A G\n1 c 0 40 C G\n")
        (d / "qc").write_text('{"n_samples":16}')
        (d / "windows").write_text("name\tQTL_ID\tchrom\tstart\tend\nw\tq\t1\t20\t40\n")
        (d / "gwas").write_text("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tMODEL\n"
                                "a\t1\t20\tA\tC\t22\t1\tgemma_lmm\nb\t1\t30\tA\tG\t3\t1\tgemma_lmm\n"
                                "c\t1\t40\tC\tG\t9\t1\tgemma_lmm\n")
        (d / "gemma").write_text("".join(f"{i}\n" for i in range(15)) + "NA\n")
        log = (f"## GEMMA null model inputs = -p {d}/gemma -k {d}/K -c {d}/C\n"
               "## number of total individuals = 16\n## number of analyzed individuals = 15\n"
               "## number of total SNPs/var = 3\n## number of analyzed SNPs/var = 3\n"
               "## vg estimate in the null model = 1\n## ve estimate in the null model = 2\n")
        (d / "log").write_text(log)
        K = np.diag(np.arange(1., 17.))
        np.savetxt(d / "K", K)
        np.savetxt(d / "C", np.column_stack([np.ones(16), np.arange(16)%3]))
        argv = ["susie", "--solver", "original", "--bfile", str(d / "geno"), "--qc-json", str(d / "qc"),
                "--trait-file", str(self.trait), "--windows-tsv", str(d / "windows"),
                "--gwas-tsv", str(d / "gwas"), "--susie-dir", str(d), "--out-dir", str(d),
                "--plink", "plink", "--kin", str(d / "K"), "--covariates", str(d / "C"),
                "--gemma-log", str(d / "log"), "--gemma-pheno", str(d / "gemma"), "--batch", "StudyA"]
        solver = Mock()
        solver.susie.return_value = {"PIP": [[.8], [.2]], "converged": True, "sigmasq": .8, "tausq": .1}
        solver.cred.return_value = [[0]]

        def plink(cmd, **kwargs):
            raw = Path(cmd[cmd.index("--out") + 1]).with_suffix(".raw")
            raw.write_text("FID IID PAT MAT SEX PHENOTYPE a_A b_A c_C\n" + "".join(
                f"fam I{i} 0 0 0 0 {i%2} {i//5} {i%3}\n" for i in reversed(range(15))))
            return subprocess.CompletedProcess(cmd, 0)

        with patch.dict(sys.modules, {"susieinf": solver}), patch.object(sys, "argv", argv), \
                patch.object(sys, "path", list(sys.path)), patch.object(subprocess, "run", plink):
            runner.main()
            (summary,) = json.loads((d / "susie_summary.json").read_text())
            self.assertEqual(summary["input_mode"], "matched")
            self.assertEqual(summary["source_batch"], "StudyA")
            self.assertLessEqual(summary["z_ld_ratio"], 1.)
            self.assertEqual(summary["null_vg_over_ve"], .5)
            self.assertEqual(summary["excluded_snps"]["collinear_with_covariates"], 1)
            pips = list(csv.DictReader((d / "susie_all_pips.tsv").read_text().splitlines(), delimiter="\t"))
            self.assertEqual([r["SNP"] for r in pips], ["a", "b"])
            self.assertEqual(float(pips[0]["z"]), 22.)
            self.assertEqual(pips[0]["SuSiE_Input"], "matched")
            from workflow.scripts.stage11.gene_triangulation import read_susie
            source = {"Source_Trait": "Height", "Source_Batch": "StudyA", "SuSiE_Input": "matched"}
            _, evidence, _ = read_susie(d / "susie_all_pips.tsv", {"w": "q"}, source)
            self.assertEqual(len(evidence["q"]), 2)
            score = solver.susie.call_args.args[0]
            np.testing.assert_allclose([float(r["z_input"]) for r in pips], score, atol=1e-9)
            self.assertFalse(np.allclose(score, [22, 3]))
            runner.main()
            self.assertEqual(solver.susie.call_count, 1)
            (d / "log").write_text(log.replace("= 2\n", "= 1\n"))
            runner.main()
            self.assertEqual(solver.susie.call_count, 2)
            self.assertFalse(np.allclose(solver.susie.call_args.args[0], score))
            (d / "gwas").write_text((d / "gwas").read_text().replace("gemma_lmm","rmvp_mlm"))
            with self.assertRaisesRegex(ValueError, "gemma_lmm"):
                runner.main()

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
        argv = ["susie", "--solver", "original", "--bfile", str(d / "geno"), "--qc-json", str(d / "qc"),
                "--trait-file", str(self.trait), "--windows-tsv", str(d / "windows"),
                "--gwas-tsv", str(d / "gwas"), "--susie-dir", str(d), "--out-dir", str(d),
                "--plink", "plink", "--input-mode", "wald"]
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
            self.assertEqual((row["z_input"], row["SuSiE_Input"]), ("-2", "wald"))
            self.assertEqual(list(csv.DictReader(pips.read_text().splitlines(),delimiter="\t"))[1]["cs_id"],"CS1,CS2")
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
