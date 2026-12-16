"""Regression tests for sparse or empty allele-pyramiding inputs."""
import unittest
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from workflow.scripts.stage13 import s13_part2_locus_deepdive_and_pyramiding as module


class PyramidingTest(unittest.TestCase):
    def test_empty_selection_retains_panel_ids(self):
        with TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "panel"
            prefix.with_suffix(".fam").write_text("A A 0 0 0 -9\nB B 0 0 0 -9\n")
            genotype, _, _ = module.extract_plink_genotypes("unused", prefix, [], tmp)
            self.assertEqual(list(genotype.index), ["A", "B"])

    @patch("matplotlib.figure.Figure.savefig")
    def test_constant_and_valid_scores_then_no_loci(self, _savefig):
        ids = [f"ID{i}" for i in range(60)]
        meta = pd.DataFrame({"Taxa": ids, "亚种": "Indica", "品种名": ids, "Z编号": ids})
        genotypes = pd.DataFrame({"A": [0, 2] * 30, "B": [2, 0] * 30}, index=ids)
        phenos = pd.DataFrame({"Taxa": ids, "QLZ_BLUP": np.repeat(np.arange(30), 2),
                               "SSLS_BLUP": [0, 1] * 30, "ZG_BLUP": 1})
        loci = [dict(Trait=t, QTL_ID=s, Rep_SNP=s, CHR=1, Min_P="1e-10", Rep_BP=bp)
                for t, s, bp in [("QLZ_BLUP", "A", 10), ("QLZ_BLUP", "B", 2000000),
                                 ("SSLS_BLUP", "A", 10), ("ZG_BLUP", "A", 10)]]
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for selected in [loci, []]:
                module.run_module4_subpop_and_pyramiding(
                    root, "tag", selected, [], [], phenos, meta, genotypes,
                    {"A": ("A", "A"), "B": ("B", "G")}, {}, root)
                audit = pd.read_csv(root / "Pyramiding_5Fold_CV_Audit.tsv", sep="\t", index_col="Trait")
                scores = pd.read_csv(root / "Elite_Allele_Pyramiding_926Accessions.tsv", sep="\t")
                self.assertEqual(len(audit), 6)
                self.assertTrue((scores.Composite_N_Traits == int(bool(selected))).all())
                if selected:
                    self.assertEqual(audit.at["QLZ_BLUP", "Status"], "CONSTANT_SCORE_OR_PHENOTYPE")
                    self.assertEqual(audit.at["ZG_BLUP", "Status"], "CONSTANT_SCORE_OR_PHENOTYPE")
                    self.assertEqual(audit.at["SSLS_BLUP", "CV5_Status"], "OK")
                    self.assertEqual(audit.at["SSLS_BLUP", "CV5_Signed_R2"], 1)
                else:
                    self.assertTrue(audit.CV5_Signed_R2.isna().all())
                    self.assertTrue(scores.Composite_6Trait_Elite_Index.isna().all())
