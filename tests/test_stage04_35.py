"""Stage 04 raw-format validation and cross-model reporting regressions."""
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


S04 = Path(__file__).resolve().parents[1] / "workflow/scripts/stage04"
GEMMA = "chr\trs\tps\tallele1\tallele0\tbeta\tse\tp_wald\n"
GOOD = "1\ta\t105\tG\tT\t-2.1\t0.2\t1e-7\n"


def tsv(path):
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class TestStage04(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        (self.d / "qc.json").write_text('{"n_snps_M":2,"bonf_p":0.025,"sugg_p":0.5}')
        (self.d / "test.bim").write_text("1 a 0 105 T G\n1 b 0 198 A T\n")

    def cli(self, tool, *args, error=None):
        run = subprocess.run([sys.executable, S04 / (tool + ".py"), *args], cwd=self.d,
                             capture_output=True, text=True)
        if error:
            self.assertNotEqual(run.returncode, 0)
            self.assertIn(error, run.stderr)
        else:
            self.assertEqual(run.returncode, 0, run.stderr)

    def standardize(self, model, raw, *options, error=None):
        (self.d / "raw").write_text(raw)
        self.cli("standardize_gwas", "--model", model, "--trait", "U", "--raw-file", "raw",
                 "--bim", "test.bim", "--qc-json", "qc.json", "--out-gwas", f"{model}.U.gwas.tsv",
                 "--out-sig", f"{model}.U.sig.tsv", "--out-lambda", f"{model}.json",
                 *options, error=error)
        if not error:
            return (tsv(self.d / f"{model}.U.gwas.tsv"),
                    json.loads((self.d / f"{model}.json").read_text()))

    def overview(self, *models):
        for workers in ("1", "3"):
            self.cli("aggregate_lambda_qc", "--inputs", *(f"{m}.json" for m in models),
                     "--workers", workers, "--out", "qc" + workers)
            self.cli("summarize_all_traits_overview", "--lambda-qc", "qc" + workers, "--std-dir", ".",
                     "--traits-csv", "U", "--models-csv", ",".join(models), "--workers", workers,
                     "--out", "overview" + workers)
        for name in ("qc", "overview"):
            self.assertEqual((self.d / (name + "1")).read_bytes(), (self.d / (name + "3")).read_bytes())
        return tsv(self.d / "overview3")[0]

    def test_emmax_versions_and_orientation(self):
        rows, meta = self.standardize("emmax", "a -2 1e-7\nb 0.1 0.2\n")
        self.assertTrue(meta["snp_count_match"])
        self.assertEqual(meta["n_without_se"], 2)
        self.assertEqual((rows[0]["A1"], rows[0]["SE"], rows[0]["STAT"]), ("T", "NA", "NA"))
        self.assertAlmostEqual(float(rows[0]["BETA"]), 2.)
        rows, _ = self.standardize("emmax_cov", "a -2 0.2 1e-7\nb 0.1 0.2 0.8\n")
        self.assertAlmostEqual(float(rows[0]["STAT"]), 10.)

    def test_susie_source_requires_standard_errors(self):
        self.standardize("emmax", "a -2 1e-7\nb 0.1 0.2\n", "--require-se", error="standard error")
        self.assertFalse((self.d / "emmax.U.gwas.tsv").exists())
        for invalid in ("NA", "0", "Inf", "-1", "NaN"):
            with self.subTest(se=invalid):
                self.standardize("emmax", f"a -2 {invalid} 1e-7\nb 0.1 0.2 0.8\n", "--require-se",
                                 error="standard error")
                self.assertFalse((self.d / "emmax.U.gwas.tsv").exists())
        rows, _ = self.standardize("emmax_cov", "a -2 0.2 1e-7\nb 0.1 0.2 0.8\n", "--require-se")
        self.assertEqual(len(rows), 2)

    def test_gemma_filter_count_is_distinct_from_invalid_result(self):
        (self.d / "run.log").write_text(
            "## number of total SNPs/var = 2\n## number of analyzed SNPs/var = 1\n"
            "## number of total individuals = 3\n## number of analyzed individuals = 2\n")
        (self.d / "trait").write_text("one 4.0\ntwo NA\nthree 5.0\n")
        options = ("--gemma-log", "run.log", "--trait-file", "trait")
        rows, meta = self.standardize("gemma_lmm", GEMMA + GOOD, *options)
        self.assertEqual(float(rows[0]["BETA"]), 2.1)
        self.assertEqual((meta["expected_M"], meta["n_model_filtered"], meta["n_invalid"]), (2, 1, 0))
        self.overview("gemma_lmm")
        self.assertEqual(tsv(self.d / "qc3")[0]["Count_Match"], "PASS")
        invalid = "1\tb\t198\tA\tT\tnan\t0.2\t1e-20\n"
        rows, meta = self.standardize("gemma_lmm", GEMMA + GOOD + invalid)
        self.assertFalse(meta["snp_count_match"])
        self.assertEqual(meta["n_invalid"], 1)
        self.assertEqual(meta["top"]["snp"], "a")
        self.assertEqual(len(rows), 1)
        (self.d / "trait").write_text("one 4.0\ntwo 1.0\nthree 5.0\n")
        self.standardize("gemma_lmm", GEMMA + GOOD, *options, error="sample counts")

    def test_rmvp_vcf_maps_and_pooled_counts(self):
        for labels in ("REF,ALT", "A1,A2"):
            header = f"SNP,CHROM,POS,{labels},Effect,SE,U.MLM\n"
            rows, _ = self.standardize("rmvp_mlm", header +
                                       "a,Chr1,105,G,T,2,0.2,1e-7\nb,Chr1,198,T,A,0.1,0.1,0.2\n")
            self.assertEqual((rows[0]["A1"], float(rows[0]["BETA"])), ("T", 2.))
        self.standardize("emmax", "a -1 0.002\nb 0.2 0.001\n")
        result = self.overview("emmax", "rmvp_mlm")
        self.assertEqual((result["Total_Bonf_SNPs"], result["N_Bonf_Model_Hits"]), ("2", "3"))
        self.assertEqual(result["Best_Model"], "rmvp_mlm")

    def test_no_suggestive_hits_still_report_full_scan_min(self):
        self.standardize("emmax", "a 0.12 0.7\nb -0.16 0.6\n")
        result = self.overview("emmax")
        self.assertEqual((result["Total_Bonf_SNPs"], result["Top_SNP"], result["Min_P"]), ("0", "b", "0.6"))

    def test_reject_unusable_or_ambiguous_records(self):
        for model, raw, error in [
            ("emmax", "", "no usable"),
            ("emmax", "a 0 -1\nb NaN 0.1\n", "no usable"),
            ("emmax", "a 0.1 0.2\nb 0.5 0.3 0.2\n", "consistent"),
            ("emmax", "a 1 0.1\na 1 0.2\n", "duplicate SNP"),
            ("gemma_lmm", GEMMA + GOOD.replace("\ta\t", "\tother\t"), "unknown"),
            ("gemma_lmm", GEMMA + GOOD.replace("105", "106"), "coordinates"),
            ("rmvp_mlm", "SNP,CHR,BP,REF,ALT,Effect,SE,P\na,1,105,C,T,2,0.2,1e-7\n", "alleles"),
            ("rmvp_mlm", "SNP,CHR,BP,REF,ALT,Effect,SE,OTHER.MLM\n", "missing columns"),
        ]:
            with self.subTest(model=model, error=error):
                self.standardize(model, raw, error=error)
                self.assertFalse((self.d / f"{model}.U.gwas.tsv").exists())
                self.assertFalse(list(self.d.glob("*.tmp")))
