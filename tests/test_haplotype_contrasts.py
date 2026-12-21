"""Synthetic rank, F-reference and file-contract checks for Stage 11."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy import stats

from workflow.scripts.stage11 import validate_gene_haplotypes as hap


class ContrastTests(unittest.TestCase):
    def setUp(self):
        self.pc = np.repeat([0.0, 1.0], 100)
        self.q = np.column_stack((np.ones(200), self.pc))
        self.y = 10 * self.pc + np.tile(np.arange(10) - 4.5, 20)
        self.kin = np.eye(200)

    def test_perfect_population_confounding(self):
        # Old pseudo-inverse test reported P = 7.64e-132 with zero added df.
        args = self.y, self.q, self.pc[:, None], self.kin
        result = hap.test_contrast(*args)
        self.assertEqual((result.status, result.df), ("NOT_ESTIMABLE", 0))
        self.assertTrue(math.isnan(hap.wald_hap_p(*args)))

    def test_partially_confounded_multigroup(self):
        groups = np.column_stack((self.pc, (self.pc == 0) & (np.arange(200) % 2 == 0)))
        result = hap.test_contrast(self.y, self.q, groups, self.kin)
        self.assertEqual((result.status, result.df), ("PARTIAL_ALIAS", 1))
        self.assertTrue(math.isnan(result.p))

    def test_nearly_confounded(self):
        q = self.q.copy()
        q[:, 1] += 1e-10 * np.sin(np.arange(200))
        result = hap.test_contrast(self.y, q, self.pc[:, None], self.kin)
        self.assertEqual(result.status, "ILL_CONDITIONED")
        self.assertTrue(math.isnan(result.p))

    def test_valid_multigroup_matches_nested_ols_for_identity_kinship(self):
        h = np.eye(3)[np.arange(200) % 3, 1:]
        y = self.y + h[:, 0] * 2.0
        full = np.column_stack((self.q, h))
        rss0 = np.linalg.lstsq(self.q, y, rcond=None)[1][0]
        rss1 = np.linalg.lstsq(full, y, rcond=None)[1][0]
        expected = stats.f.sf((rss0 - rss1) / 2 / (rss1 / 196), 2, 196)
        # Redundant nuisance covariates must not use additional residual df.
        result = hap.test_contrast(y, np.column_stack((self.q, self.pc)), h, self.kin)
        self.assertEqual((result.status, result.df), ("OK", 2))
        self.assertLess(expected, 0.05)
        self.assertAlmostEqual(result.p, expected, delta=expected * 1e-8)

    def test_related_samples_match_direct_gls_reference(self):
        # Independent dense GLS calculation with a non-diagonal block kinship.
        n = 40
        rng = np.random.default_rng(28)
        family = np.repeat(np.arange(8), 5)
        kin = (family[:, None] == family[None, :]).astype(float)
        q = np.column_stack((np.ones(n), rng.normal(size=n)))
        h = (np.arange(n) % 2)[:, None]
        x = np.column_stack((q, h))
        y = rng.normal(size=8)[family] + 0.2 * rng.normal(size=n) + 0.1 * h[:, 0]
        fits = []
        for h2 in (0, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95):
            v = h2 * kin + (1 - h2) * np.eye(n)
            weight = np.linalg.inv(v)
            cov = np.linalg.inv(x.T @ weight @ x)
            beta = cov @ x.T @ weight @ y
            res = y - x @ beta
            rss = res @ weight @ res
            deviance = np.linalg.slogdet(v)[1] + n * math.log(rss / n)
            f = beta[-1] ** 2 / (cov[-1, -1] * rss / (n - 3))
            fits.append((deviance, h2, stats.f.sf(f, 1, n - 3)))
        _, chosen_h2, p = min(fits)
        self.assertGreater(chosen_h2, 0)
        result = hap.test_contrast(y, q, h, kin)
        self.assertEqual(result.status, "OK")
        self.assertAlmostEqual(result.p, p, delta=p * 1e-8)

    def test_alias_and_invalid_variance_paths_do_not_return_p(self):
        h = np.tile([0, 1], 100)[:, None]
        for y, q, k, status in (
            (self.pc, self.q, self.kin, "ZERO_RESIDUAL_VARIANCE"),
            (self.y, self.q, -self.kin, "INVALID_KINSHIP"),
            (self.y, self.q, self.kin * np.nan, "NONFINITE_INPUT"),
            (self.y[:20], np.eye(20)[:, 1:], np.eye(20), "NO_RESIDUAL_DF"),
        ):
            with self.subTest(status=status):
                result = hap.test_contrast(y, q, 1 - h[:len(y)], k)
                self.assertEqual(result.status, status)
                self.assertTrue(math.isnan(result.p))

    def test_pc_alignment(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "q.tsv"
            p.write_text("IID\tPC1\nb\t1\na\t2\n")
            np.testing.assert_array_equal(hap.aligned_pcs(p, ["a", "b"]), [[2], [1]])
            with self.assertRaises(ValueError):
                hap.aligned_pcs(p, ["a", "c"])
            p.write_text("IID\tPC1\nb\t1\nb\t2\n")
            with self.assertRaises(ValueError):
                hap.aligned_pcs(p, ["b", "b"])

    def test_exact_sequence_groups_and_missing_depth(self):
        # Both strings shared the former six-character MD5 prefix ead83e.
        a, b = "0000000020202202", "0002002222002000"
        sequences = {"a": a, "b": b, "c": a}
        calls = {i: list(s) for i, s in sequences.items()}
        depths = {i: [2] * 16 for i in calls}
        groups = hap.haplotype_groups(calls, depths, 0.2, 2)
        self.assertNotEqual(groups["a"], groups["b"])
        self.assertEqual(groups["a"], groups["c"])
        depths["a"] = [20] * 15
        depths["b"] = [1] * 16
        self.assertEqual(hap.haplotype_groups(calls, depths, 0.2, 2),
                         {"a": "Depth_Missing", "b": "Untyped", "c": "Hap_L001"})
        self.assertEqual(hap.haplotype_groups(calls, depths, 0.2, 0), groups)

    def test_cli_status_and_fdr(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            n = 40
            (root / "config").write_text("gene_prioritization: {min_hap_samples: 5, untyped_miss_cut: 0.2, untyped_dp_cut: 2}\n")
            (root / "top-genes").write_text(
                "QTL_ID\tGene_ID\tKnown_Symbol\tCHR\tStart\tEnd\tIs_TE\n"
                + "".join(f"q{i}\tg{i}\tx\t1\t{i}\t{i}\tNo\n" for i in range(1, 4)))
            (root / "subpop-tsv").write_text("Sample\tSubpop\n")
            (root / "clean-fam").write_text("".join(f"0 s{i}\n" for i in range(n)))
            (root / "q-uni").write_text("IID\tPC1\n" + "".join(f"s{i}\t{i//20}\n" for i in reversed(range(n))))
            (root / "pheno-tsv").write_text("Taxa\tT\n" + "".join(f"s{i}\t{(i//20)*10+i%5}\n" for i in range(n)))
            np.savetxt(root / "kin", np.eye(n))

            def query(groups):
                cells = [f"s{i}={gt}:8" for i, gt in enumerate(groups)]
                return subprocess.CompletedProcess([], 0, stdout="1\tA\tG\t" + "\t".join(cells) + "\n")

            header = "##FORMAT=<ID=GT,Number=1>\n"
            responses = [
                subprocess.CompletedProcess([], 0, stdout=header + "##FORMAT=<ID=DP,Number=1>\n"),
                query(["0/0"] * 20 + ["1/1"] * 20),
                query(["0/0", "1/1"] * 20),
                query(["0/0"] * 20 + ["./."] * 20),
            ]
            args = ["hap", "--primary-trait", "T"]
            for key in ("config", "top-genes", "raw-vcf", "clean-fam", "pheno-tsv", "subpop-tsv",
                        "q-uni", "kin", "sif", "out-strat", "out-contrasts"):
                args.extend(["--" + key, str(root / key)])
            with patch.object(sys, "argv", args), patch.object(subprocess, "run", side_effect=responses):
                hap.main()
            with (root / "out-contrasts").open() as f:
                alias, valid, missing = csv.DictReader(f, delimiter="\t")
            self.assertEqual(alias["Hap_Test_Status"], "NOT_ESTIMABLE")
            self.assertEqual(alias["Effective_Hap_DF"], "0")
            self.assertEqual(alias["QK_Net_Contrast_P"], "NA")
            self.assertEqual(alias["QK_FDR_Trait"], "NA")
            self.assertEqual(valid["Hap_Test_Status"], "OK")
            self.assertEqual(valid["QK_FDR_Trait"], valid["QK_Net_Contrast_P"])
            self.assertEqual(missing["Untyped_Test_Status"], "NOT_ESTIMABLE")
            self.assertEqual(missing["Untyped_Sensitivity_QK_P"], "NA")
            self.assertEqual(valid["Depth_Status"], "OK")

            expected = [(root / f).read_bytes() for f in ("out-strat", "out-contrasts")]

            def by_region(cmd, **kwargs):
                if "-r" not in cmd:
                    return responses[0]
                region = cmd[cmd.index("-r") + 1]
                return responses[int(region.split("-")[-1])]

            with patch.object(sys, "argv", args + ["--workers", "3"]), \
                    patch.object(subprocess, "run", side_effect=by_region):
                hap.main()
            self.assertEqual(expected, [(root / f).read_bytes() for f in ("out-strat", "out-contrasts")])

            # A diagnostic P near the threshold must round-trip as the value that triggered review.
            edge = 0.0499999
            mixed = [*responses[:3], query(["0/0", "./."] * 20)]
            with patch.object(sys, "argv", args), patch.object(subprocess, "run", side_effect=mixed), \
                    patch.object(hap, "test_contrast", return_value=hap.HapTest("OK", edge, 1, 1.0)):
                hap.main()
            with (root / "out-contrasts").open() as f:
                _, _, boundary = csv.DictReader(f, delimiter="\t")
            self.assertEqual(float(boundary["Untyped_Sensitivity_QK_P"]), edge)

            # A site INFO tag cannot substitute for sample-specific depth.
            responses[0].stdout = header + "##INFO=<ID=DP,Number=1>\n"
            with patch.object(sys, "argv", args), patch.object(subprocess, "run", side_effect=responses):
                hap.main()
            with (root / "out-contrasts").open() as f:
                _, absent, _ = csv.DictReader(f, delimiter="\t")
            self.assertEqual(absent["Hap_Test_Status"], "FORMAT_DP_ABSENT")
            self.assertEqual(absent["N_Depth_Missing_Pheno"], str(n))
            self.assertEqual(absent["N_Untyped_Pheno"], "0")
            self.assertEqual(absent["QK_Net_Contrast_P"], "NA")
            self.assertEqual(absent["Untyped_Sensitivity_QK_P"], "NA")


if __name__ == "__main__":
    unittest.main()
