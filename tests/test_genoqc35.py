"""Stage 01 and 03 regression checks on small, generated inbred panels."""
import csv
import gzip
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
RULES = ROOT / "workflow/rules"


class TestPanelQC(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.w = Path(tmp.name)

    def test_ld_shards_are_validated_before_aggregation(self):
        from workflow.scripts.stage03.run_poplddecay_parallel import read_stat
        path = self.w / "Chr3.stat.gz"
        header = "#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n"
        row = "1\t0.5982\tNA\t120.8319\tNA\t202\n"
        def parse(text):
            with gzip.open(path, "wt") as stream:
                stream.write(text)
            return list(read_stat(path, 500))
        self.assertEqual(parse(header + row), [(1, 120.8319, 202)])
        for text in (header, row, header + row * 2, header + row[:-5] + "\n",
                     header + row.replace("120.8319", "nan"), header + row.replace("202", "0"),
                     header + row.replace("0.5982", "0.33"), header + row.replace("NA", "bad"),
                     header + row.replace("1\t0.", "500001\t0.")):
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse(text)

    def invoke(self, *args, success=True):
        result = subprocess.run(args, cwd=self.w, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=120)
        self.assertEqual(result.returncode == 0, success, result.stdout[-3500:])
        return result.stdout

    def need_r(self, *packages):
        if not shutil.which("Rscript"):
            self.skipTest("Rscript unavailable")
        check = "quit(status=as.integer(!all(sapply(c(" + ",".join(map(repr, packages)) + \
            "),requireNamespace,quietly=TRUE))))"
        if subprocess.run(["Rscript", "-e", check], cwd=self.w).returncode:
            self.skipTest("requires R packages " + ", ".join(packages))

    def test_incomplete_variant_report_cannot_appear_as_zero_missingness(self):
        (self.w / "stats").write_text("CHR SNP A1 A2 counts\n1 m A T 12 0 15 0 0 3\n")
        (self.w / "lm").write_text("CHR SNP N_MISS N_GENO F_MISS\n")
        msg = self.invoke(sys.executable, SCRIPTS / "stage01/filter_selfing_variants.py",
                          "--frqx", "stats", "--lmiss", "lm", "--out-snplist", "keep",
                          "--out-stats", "out", "--out-fdist", "dist", success=False)
        self.assertIn("Inconsistent PLINK reports", msg)
        self.assertFalse((self.w / "out").exists())

    def test_fam_alignment_and_invalid_pca(self):
        (self.w / "fam").write_text("A 01\nB 02\n")
        cmd = (sys.executable, SCRIPTS / "stage03/export_covariates.py",
               "--eigenvec", "vec", "--fam", "fam", "--num-pcs", "1", "--out-dir", "cov")
        (self.w / "vec").write_text("B 02 -.4\nA 01 .3\n")
        self.invoke(*cmd)
        self.assertEqual((self.w / "cov/q_gemma.txt").read_text(), "1\t.3\n1\t-.4\n")
        for bad in ("B 02 nan", "C 02 -.4", "B 02 -.4\nB 02 .2"):
            (self.w / "vec").write_text("A 01 .3\n" + bad + "\n")
            self.invoke(*cmd, success=False)

    def test_structure_k_uses_only_listed_inputs_and_validates_q(self):
        self.need_r("data.table", "ggplot2")
        (self.w / "fam").write_text("A 01 0 0 0 -9\nB 02 0 0 0 -9\n")
        for k, cv in [(2, .5), (3, .4), (7, .01)]:
            (self.w / f"panel.{k}.Q").write_text(("1" + " 0" * (k - 1) + "\n") * 2)
            (self.w / f"admix.{k}.log").write_text(f"CV error (K={k}): {cv}\n")
        code = f'''source("{SCRIPTS}/stage03/infer_subpop.R")
x <- read_admixture("fam", c("panel.2.Q","panel.3.Q"), c("admix.2.log","admix.3.log"))
stopifnot(x$best_k == 3, identical(x$samples,c("01","02")))'''
        self.invoke("Rscript", "-e", code)
        (self.w / "panel.2.Q").write_text("1 0\n")
        self.assertIn("Invalid ADMIXTURE matrix", self.invoke("Rscript", "-e", code, success=False))

    @unittest.skipUnless(shutil.which("zcat"), "requires zcat")
    def test_ld_bins_weight_each_snp_pair(self):
        self.need_r("data.table", "ggplot2")
        with gzip.open(self.w / "stats.gz", "wt") as fh:
            fh.write("#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n")
            for d, r2, n in [(500, .8, 200), (1200, .6, 900), (1400, .1, 100), (2400, .15, 500)]:
                fh.write(f"{d}\t{r2}\tNA\t{r2*n}\tNA\t{n}\n")
        self.invoke("Rscript", SCRIPTS / "stage03/plot_ld_decay.R", "decay", "All=stats.gz")
        with (self.w / "decay.summary.tsv").open() as fh:
            row = next(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(row["Half_decay_kb"], "3")

    @unittest.skipUnless(shutil.which("pdftotext"), "requires pdftotext")
    def test_full_eigenvalue_denominator(self):
        self.need_r("data.table", "ggplot2", "RColorBrewer")
        (self.w / "vec").write_text("A 01 .4 .5\nB 02 .3 .2\nC 03 .5 .6\n")
        (self.w / "pop").write_text("01 P1\n02 P1\n03 P2\n")
        (self.w / "values").write_text("5\n3\n2\n")
        cmd = ("Rscript", SCRIPTS / "stage03/plot_pca.R", "vec", "values", "pop", "pca", "2")
        self.invoke(*cmd)
        self.assertIn("PC1 (50.00%)", self.invoke("pdftotext", "pca.pc1_pc2.pdf", "-"))
        (self.w / "values").write_text("5\n3\n")
        self.assertIn("full finite eigenvalue spectrum", self.invoke(*cmd, success=False))

    @unittest.skipUnless(all(shutil.which(tool) for tool in ("snakemake", "bcftools", "plink", "bgzip")),
                         "needs Snakemake, bcftools, PLINK 1.9 and bgzip")
    def test_stage01_rules_with_real_plink(self):
        self.need_r("data.table", "ggplot2")
        names = [f"i{i:03d}" for i in range(100)]
        (self.w / "keep").write_text("\n".join(names) + "\n")
        (self.w / "traits").write_text("Taxa\tT\n" + "".join(f"{i}\t1\n" for i in names))
        (self.w / "map").write_text("Chr1\t1\n")
        rows = ["##fileformat=VCFv4.2", "##contig=<ID=Chr1,length=5000>",
                '##FILTER=<ID=LowQual,Description="bad site">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names)]
        rng = random.Random(2048)
        for pos in range(1, 505):
            calls = ["1/1" if rng.random() < .3 else "0/0" for _ in names]
            calls[1] = calls[0]  # identical accessions
            if pos == 3:
                calls = ["1/1"] * 4 + ["0/0"] * 96
            if pos == 4:
                calls[:26] = ["./."] * 26
            flag = {1: "LowQual", 2: "."}.get(pos, "PASS")
            rows.append(f"Chr1\t{pos}\t.\tA\tT\t.\t{flag}\t.\tGT\t" + "\t".join(calls))
        (self.w / "raw").write_text("\n".join(rows) + "\n")
        self.invoke("bcftools", "view", "-Oz", "-o", "raw.gz", "raw")
        self.invoke("bcftools", "index", "-t", "raw.gz")
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg.pop("panel_dir")
        cfg["qc"]["scratch_min_kb"] = 1024  # 504 simulated records
        cfg["project_dir"] = str(ROOT)
        for key in ("output_dir", "log_dir", "benchmark_dir", "tmpdir"):
            cfg[key] = str(self.w / key)
        cfg["input"].update(vcf="raw.gz", traits_table="traits", keep_samples_list="keep", chrom_map="map")
        cfg["traits"].update(gwas_traits=["T"], primary_trait="T")
        cfg["runtime"].update(host_python=sys.executable, host_plink=shutil.which("plink"))
        (self.w / "cfg").write_text(yaml.safe_dump(cfg))
        # Exercise actual Stage 01 shell rules with local binaries in place of the HPC container.
        (self.w / "Snakefile").write_text(f'configfile: "cfg"\ninclude: "{RULES}/common.smk"\n'
                                          f'SING = ""\ninclude: "{RULES}/stage01_genotype_qc.smk"\n'
                                          f'include: "{RULES}/hd_panel.smk"\n')
        self.invoke("snakemake", "--cores", "2", "--scheduler", "greedy", "gapit_hd_panel")
        out = self.w / "output_dir/Stage01_GenotypeQC"
        self.assertEqual((out / "01.raw_subset/vcf_filter_counts.tsv").read_text().splitlines()[1], "502\t1\t1")
        bim = [x.split()[1] for x in (out / "rice946.final_clean.bim").read_text().splitlines()]
        with (out / "03.variant_qc/variant_qc_stats.tsv").open() as fh:
            self.assertEqual(bim, [r["SNP"] for r in csv.DictReader(fh, delimiter="\t")])
        import json
        qc = json.loads((out / "qc_metrics.json").read_text())
        hd = (out / "rice946.ldprune_hd.bim").read_text().splitlines()
        self.assertGreater(len(hd),0)
        self.assertEqual(qc["panel_hd_snps"],len(hd))
        self.assertIn("Chr1__2", bim)
        self.assertTrue({"Chr1__1", "Chr1__3", "Chr1__4"}.isdisjoint(bim))
        with (out / "02.sample_qc/rice946.sample_qc_summary.tsv").open() as fh:
            first = next(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(float(first["MAX_PIHAT"]), 1)
            self.assertEqual(first["REMOVED"], "0")
