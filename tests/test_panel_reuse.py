"""Round-trip the Stage03 adapters and a new trait batch without any raw VCF."""
import argparse
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from gwas import ROOT, initialize


class PanelTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.geno = self.root / "Stage01_GenotypeQC"
        self.structure = self.root / "Stage03_StructureLD"
        self.pc = self.structure / "covariates"
        self.kin = self.structure / "kinship"
        self.kin.mkdir(parents=True)
        ids = [f"{i:03}" for i in range(16)]
        self.ids = ids
        for folder, file in ((self.geno, "03.variant_qc/variant_qc_stats.tsv"),
                             (self.structure, "ld_decay/ld_decay.summary.tsv"),
                             (self.structure, "ldblock/global_ldblock.done")):
            path = folder / file
            path.parent.mkdir(parents=True)
            path.write_text("data\n")
        qc = dict(n_samples=16, n_snps_M=1, panel30k_snps=1)
        (self.geno / "qc_metrics.json").write_text(json.dumps(qc))
        for stem in ("final_clean", "ldprune_30k"):
            (self.geno / f"rice946.{stem}.fam").write_text("".join(f"F {i} 0 0 0 -9\n" for i in ids))
            (self.geno / f"rice946.{stem}.bim").write_text("1 snp 0 1 A T\n")
            (self.geno / f"rice946.{stem}.bed").write_bytes(b"\x6c\x1b\x01" + bytes(4))
        self.vcf("final_clean", ids)
        self.vcf("keep", ids + ["extra"])
        (self.structure / "admixture").mkdir()
        (self.structure / "admixture/sample_subpop.tsv").write_text(
            "Sample\tSubpop\n" + "".join(f"{i}\tA\n" for i in ids))
        (self.kin / "kinship.ids.tsv").write_text("".join(f"F\t{i}\n" for i in ids))
        (self.kin / "kinship.sXX.txt").write_text(
            "".join(" ".join(str(int(i == j)) for i in ids) + "\n" for j in ids))
        eigen = self.root / "pca"
        eigen.write_text("".join(f"F {i} {int(i)} 1 2 3\n" for i in reversed(ids)))
        subprocess.run([sys.executable, ROOT / "workflow/scripts/stage03/export_covariates.py",
                        "--fam", self.geno / "rice946.final_clean.fam", "--eigenvec", eigen,
                        "--out-dir", self.pc], capture_output=True, check=True)
        self.table = self.root / "data.tsv"
        self.table.write_text("ID\tHeight\n" + "".join(f"{i}\t{int(i)}\n" for i in reversed(ids)))
        self.args = argparse.Namespace(table=self.table, panel=self.root, site=ROOT / "config/config.yaml",
                                       traits=None, study_size=None, bpea=None, heritability=None)

    def vcf(self, stem, ids):
        with gzip.open(self.geno / f"rice946.{stem}.vcf.gz", "wt") as f:
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
        (self.geno / f"rice946.{stem}.vcf.gz.tbi").write_text("index")

    def test_round_trip_and_adapter_permutations(self):
        initialize(self.args, self.root / "good")
        for path in [*self.pc.iterdir(), self.kin / "kinship.ids.tsv", self.geno / "rice946.ldprune_30k.fam"]:
            with self.subTest(file=path.name):
                original = path.read_text()
                lines = original.splitlines(keepends=True)
                lines[-2:] = reversed(lines[-2:])
                path.write_text("".join(lines))
                with self.assertRaises(ValueError):
                    initialize(self.args, self.root / path.stem)
                path.write_text(original)

    def test_only_panel_samples_count_and_raw_files_are_not_required(self):
        initialize(self.args, self.root / "ok")
        cfg = yaml.safe_load((self.root / "ok/config/config.yaml").read_text())
        self.assertNotIn("vcf", cfg["input"])
        self.assertNotIn("keep_samples_list", cfg["input"])
        self.table.write_text("ID\tHeight\n" + "".join(f"{i}\t{int(i)}\n" for i in self.ids[:14])
                              + "014\tNA\n015\tNA\nextra\t3\n")
        with self.assertRaisesRegex(ValueError, "Height.*14.*15"):
            initialize(self.args, self.root / "bad")

    def test_vcf_order_and_corrupt_matrix(self):
        self.vcf("final_clean", self.ids[::-1])
        with self.assertRaisesRegex(ValueError, "VCF"):
            initialize(self.args, self.root / "bad_vcf")
        self.vcf("final_clean", self.ids)
        k = self.kin / "kinship.sXX.txt"
        k.write_text(k.read_text().replace("0", "nan", 1))
        with self.assertRaisesRegex(ValueError, "Kinship"):
            initialize(self.args, self.root / "bad_matrix")
