"""Fresh phenotype batches, stage isolation and candidate testing on synthetic inputs."""
import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import yaml

from gwas import ROOT, initialize, select_traits
from workflow.scripts.stage10.run_ricepilaf_summary import chrom_to_nb
from workflow.scripts.stage11.compare_candidates import shared_mask, write_pairs
from workflow.scripts.stage11.validate_gene_haplotypes import test_contrast as contrast
from workflow.scripts.stage13.candidate_review import correct, collect


class GeneralTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.table = self.root / "traits.tsv"
        self.table.write_text("ID\tRootLength\tMass_BLUP\nS1\t1.2\t2\nS2\tNA\t4\nS3\t3\tNA\n")

    def create(self, name, selected=None, total=None, panel=None):
        run = self.root / name
        site = self.root / "site.yaml"
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg["runtime"]["host_python"] = sys.executable
        cfg["runtime"]["snakemake_bin"] = shutil.which("snakemake") or "snakemake"
        site.write_text(yaml.safe_dump(cfg))
        args = argparse.Namespace(site=site, table=self.table, traits=selected, study_size=total,
                                  panel=panel, bpea=False, heritability=None)
        initialize(args, run)
        return run

    def test_isolated_batches(self):
        a = self.create("a")
        b = self.create("b", ["Mass_BLUP"], 20)
        with self.assertRaises(FileExistsError):
            self.create("a")
        with self.assertRaises(ValueError):
            self.create("bad", total=1)
        self.assertFalse((self.root / "bad").exists())
        for run, count in [(a, 2), (b, 20)]:
            config = yaml.safe_load((run / "config/config.yaml").read_text())
            self.assertEqual(config["consensus"]["study_wide_n_traits"], count)
            self.assertEqual(config["input"]["traits_table"], str(run / "input/traits.tsv"))
        self.assertEqual((b / "input/traits.tsv").read_text().splitlines()[0], "Taxa\tMass_BLUP")

    def test_bad_tables(self):
        for content in ("ID\tA\tA\n", "ID\tA\nx\t1\nx\t2\n", "ID\tA\nx\t1\ny\t1\n",
                        "ID\t../T\nx\t1\ny\t2\n", "ID\tA\nx\t1\ny\tInf\n", "ID\tA\nx\t1\ny\n"):
            self.table.write_text(content)
            with self.assertRaises((ValueError, SystemExit)):
                select_traits(self.table, None)

    def test_missing_panel(self):
        with self.assertRaises(ValueError):
            self.create("bad", panel=self.root)
        self.assertFalse((self.root / "bad").exists())

    @unittest.skipUnless(shutil.which("snakemake"), "needs Snakemake")
    def test_stage02_is_standalone(self):
        run = self.create("align")
        cmd = ["snakemake", "-s", str(ROOT / "workflow/step.smk"), "selected_step",
               "--cores", "2", "--config", "step=s02"]
        def invoke():
            return subprocess.run(cmd, cwd=run, text=True, capture_output=True, timeout=60)
        result = invoke()
        self.assertIn("MissingInputException", result.stdout + result.stderr)
        self.assertFalse((run / "output/Stage01_GenotypeQC").exists())
        fam = run / "output/Stage01_GenotypeQC/rice946.final_clean.fam"
        fam.parent.mkdir(parents=True)
        fam.write_text("F S3\nF S2\nF S1\n")
        result = invoke()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        clean = run / "output/Stage02_Phenotype/traits.clean.tsv"
        self.assertEqual(clean.read_text().splitlines()[1], "S3\t3.0\tNA")
        self.assertFalse((run / "output/Stage03_StructureLD").exists())

    def test_ricepilaf(self):
        for value in ("1", "1.0", "Chr01", "chr1"):
            self.assertEqual(chrom_to_nb(value), "Chr01")
        for value in ("Nb_03", "Chr13", "1.9"):
            with self.assertRaises(ValueError):
                chrom_to_nb(value)

    def test_pair_alias_and_increment(self):
        a = np.repeat(["Hap_1", "Hap_2", "Hap_3"], 12)
        b = np.repeat(["Hap_1", "Hap_2", "Hap_2"], 12)
        y = np.random.default_rng(12).normal(size=36)
        table = self.root / "pairs"
        write_pairs(table, "Height", {"region": {"g1": a, "g2": b}}, y, np.zeros((36, 0)),
                    np.eye(36), 5, lambda _: ("s", None), contrast)
        with table.open() as f:
            rows = {(r["Gene_ID"], r["Model"]): r for r in csv.DictReader(f, delimiter="\t")}
        self.assertEqual(rows["g1", "given_other"]["Status"], "PARTIAL_ALIAS")
        self.assertEqual(rows["g1", "extra_given_other"]["DF"], "1")
        self.assertEqual(rows["g2", "extra_given_other"]["Status"], "NOT_ESTIMABLE")
        self.assertEqual(rows["g1", "given_peak"]["P"], "NA")
        b[:10] = "Untyped"
        self.assertEqual(shared_mask(np.ones(36, bool), a, b, 5).sum(), 24)

    def test_bh_denominator_includes_unavailable(self):
        rows = [dict(Hap_Test_Status=s, QK_Net_Contrast_P=p, BH_Planned="NA")
                for s, p in [("OK", .03), ("INSUFFICIENT_DATA", "NA"), ("OK", .005)]]
        correct(rows)
        self.assertEqual([r["BH_Planned"] for r in rows], [.045, "NA", .015])

    def test_empty_qtls_are_valid(self):
        s8 = self.root / "Stage08_Consensus"
        s11 = self.root / "Stage11_Gene_Haplotype_Valid"
        s8.mkdir()
        s11.mkdir()
        (s8 / "Master_QTL_Consensus.tsv").write_text("QTL_ID\tN_Pheno\n")
        (s11 / "Top_Candidate_Genes_Per_QTL.tsv").write_text("QTL_ID\tGene_ID\tIs_TE\n")
        (s11 / "Top_Gene_Haplotype_Contrasts.tsv").write_text("QTL_ID\tGene_ID\tHap_Test_Status\n")
        self.assertEqual(list(collect("Height", self.root)), [])
