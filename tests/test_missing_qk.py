"""Regression tests for Stage 09 complete-case GEMMA and VCF alignment."""
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from workflow.scripts.stage09 import audit_lead_peaks as audit
from workflow.scripts.stage09 import run_conditional_lmm as cond
from workflow.scripts import vcf_depth


class CompleteCaseTest(unittest.TestCase):
    def setUp(self):
        self.group = np.repeat([0.0, 1.0], 100)
        self.q = np.column_stack((np.ones(200), self.group))
        self.x = np.array([0.] * 90 + [2.] * 10 + [0.] * 10 + [2.] * 90)
        self.y = 10 * self.group + np.tile(np.arange(10) - 4.5, 20)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.kin = self.tmp / 'K'
        self.cov = self.tmp / 'Q'

    def fit(self, x, y):
        return audit.complete_case([], self.tmp, self.kin, self.cov, self.q,
                                   "Chr1__100", "A", "T", x, y)

    def test_conditional_baseline_is_always_gemma(self):
        path = self.tmp / "baseline.tsv"
        qtls = [dict(CHR="1", QTL_ID="q", Start=1, End=50)]
        gemma = "SNP\tCHR\tBP\tP\tMODEL\nx\t1\t10\t0.05\tgemma_lmm\n"
        path.write_text(gemma)
        self.assertEqual(cond.load_gemma_baseline(path, qtls, 0)["q"], ("x", 0.05))
        path.write_text(gemma + "y\t1\t20\t0.001\trmvp_mlm\n")
        with self.assertRaisesRegex(ValueError, "gemma_lmm"):
            cond.load_gemma_baseline(path, qtls, 0)

    @patch.object(cond.subprocess, "run")
    def test_conditioning_uses_external_phenotype_and_checks_count(self, run):
        from types import SimpleNamespace
        args = SimpleNamespace(bind="/public", sif="gwas.sif", kin="K", gemma_pheno="values.txt")
        run.return_value.returncode = 0
        run.return_value.stdout = "## number of analyzed individuals = 18"
        cond.run_gemma(self.tmp / "win", args, self.cov, 0.25, 18, "cond")
        cmd = run.call_args.args[0]
        self.assertEqual(cmd[cmd.index("-p") + 1], "values.txt")
        for text in ("## number of analyzed individuals = 16", ""):
            run.return_value.stdout = text
            with self.assertRaisesRegex(ValueError, "sample count"):
                cond.run_gemma(self.tmp / "win", args, self.cov, 0.25, 18, "anchor")

    def test_non_estimable_returns_na(self):
        for x in (self.group, np.zeros(200)):
            self.assertEqual(self.fit(x, self.y), (200, "NOT_ESTIMABLE", "NA", "NA", "NA"))
        self.assertEqual(self.fit(self.x, self.group)[1], "ZERO_RESIDUAL_VARIANCE")
        self.assertEqual(self.fit(self.x, np.full(200, np.nan))[1], "INSUFFICIENT_N")

    @patch.object(audit.subprocess, "run")
    def test_failed_gemma_and_dropped_samples(self, run):
        run.return_value.returncode = 1
        run.return_value.stdout = "fixture"
        self.assertEqual(self.fit(self.x, self.y)[1:], ("FAILED_GEMMA", "NA", "NA", "NA"))

        def fake(cmd, **kwargs):
            out = Path(cmd[cmd.index("-outdir") + 1])
            self.assertEqual((out / "pheno.txt").read_text().splitlines()[:2], ["NA", "NA"])
            (out / "cc.assoc.txt").write_text("rs\nChr1__100\n")
            return subprocess.CompletedProcess(cmd, 0, "number of analyzed individuals = 200")
        run.side_effect = fake
        self.x[0] = np.nan
        self.y[1] = np.nan
        self.assertEqual(self.fit(self.x, self.y)[:2], (198, "SAMPLE_COUNT_MISMATCH"))

    def test_effect_alleles(self):
        self.assertEqual(audit.oriented_result("A", "T", 1., 0.1, 0.5, "A", "T"), ("OK", -1., 0.1, 0.5))
        self.assertEqual(audit.oriented_result("A", "C", 1., 0.1, 0.5, "A", "T")[0], "ALLELE_MISMATCH")
        self.assertEqual(audit.oriented_result("T", "A", 1., 0.1, float('nan'), "A", "T")[0], "INVALID_ESTIMATE")

    @patch.object(audit.subprocess, "run")
    def test_vcf_exact_id_order_and_failures(self, run):
        args = ([], "input.vcf.gz", "Chr1__1", "Chr1", "1", ["a", "b"], True)
        run.return_value.stdout = ("Chr1__1_2\tA\tG\ta\t1/1\t9\n"
                                   "Chr1__1\tA\tT\tb\t1|0\t6\n"
                                   "Chr1__1\tA\tT\ta\t0/0\t.\n")
        ref, alt, x, depths = audit.query_lead(*args)
        self.assertEqual((ref, alt, x.tolist(), depths), ("A", "T", [0, 1], [6]))
        run.return_value.stdout = ""
        with self.assertRaises(ValueError):
            audit.query_lead(*args)
        run.side_effect = subprocess.CalledProcessError(1, "bcftools")
        with self.assertRaises(subprocess.CalledProcessError):
            audit.query_lead(*args)

    @patch.object(audit.subprocess, "run")
    def test_anchor_requires_depth_for_all_phenotyped(self, run):
        anc = {"chrom": "Chr1", "start": 1, "end": 10}
        args = ([], "in.vcf", anc, ["a", "b", "c"], [0, 1, 2])
        self.assertEqual(cond.anchor_untyped(*args, False, {}), ("FORMAT_DP_ABSENT", {}))
        run.assert_not_called()
        run.return_value.stdout = "1\tA\tT\ta=0/0:.\tb=1/1:8\tc=0/0:1\n"
        self.assertEqual(cond.anchor_untyped(*args, True, {}), ("INCOMPLETE_ANCHOR_DP", {}))
        run.return_value.stdout = "1\tA\tT\ta=0/0:9\tb=1/1:8\tc=0/0:1\n"
        self.assertEqual(cond.anchor_untyped(*args, True, {}), ("OK", dict(a=0., b=0., c=1.)))
        run.return_value.stdout = ""
        self.assertEqual(cond.anchor_untyped(*args, True, {}), ("NO_VARIANTS", {}))

    @unittest.skipUnless(shutil.which("bcftools"), "requires bcftools")
    def test_site_depth_never_substitutes_for_sample_depth(self):
        path = self.tmp / "test.vcf"
        vcf = self.tmp / "test.vcf.gz"
        path.write_text(
            '##fileformat=VCFv4.2\n##contig=<ID=Chr1>\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n'
            'Chr1\t1\tChr1__1\tA\tT\t.\t.\tDP=99\tGT\t0/0\t1/1\n')
        subprocess.run(["bcftools", "view", "-Oz", "-o", vcf, path], check=True)
        subprocess.run(["bcftools", "index", vcf], check=True)
        has_dp = vcf_depth.has_format_dp([], vcf)
        self.assertFalse(has_dp)
        _, _, x, dp = audit.query_lead([], vcf, "Chr1__1", "Chr1", "1", ["b", "a"], has_dp)
        self.assertEqual((x.tolist(), dp), ([2., 0.], []))
        calls, depths, n = vcf_depth.region_calls([], vcf, "Chr1:1-1", ["b", "a"], has_dp)
        self.assertEqual((calls, depths, n), ({"a": ["0"], "b": ["2"]}, {"a": [], "b": []}, 1))

    @unittest.skipUnless(shutil.which("gemma"), "requires GEMMA on PATH")
    def test_real_gemma_structure_and_true_effect(self):
        x = self.x.copy()
        x[:30] = np.nan
        z = np.random.default_rng(42).normal(size=(200, 500))
        kin = z @ z.T / 500 + np.outer(self.group - 0.5, self.group - 0.5)
        np.savetxt(self.kin, kin)
        np.savetxt(self.cov, self.q)
        # Strong pooled correlation is entirely attributable to group.
        self.assertGreater(np.corrcoef(self.x, self.y)[0, 1], 0.6)
        n, status, beta, se, pv = self.fit(x, self.y)
        self.assertEqual((n, status), (170, "OK"))
        self.assertAlmostEqual(beta, 0., places=3)
        self.assertGreater(se, 0.)
        self.assertGreater(pv, 0.95)
        n, status, beta, se, pv = self.fit(x, self.y + 3 * self.x)
        self.assertEqual((n, status), (170, "OK"))
        self.assertAlmostEqual(beta, 3., places=3)
        self.assertLess(pv, 1e-6)
