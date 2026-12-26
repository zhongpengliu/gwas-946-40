"""Regression tests for sparse or empty allele-pyramiding inputs."""
import unittest
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from workflow.scripts.downstream import pyramiding as module


class PyramidingTest(unittest.TestCase):
    def test_zero_p_outranks_missing_when_selecting_leads(self):
        self.assertEqual(module.parse_float("0", default=1.), 0.)
        for value in ("NA", None, float("inf")):
            self.assertEqual(module.parse_float(value, default=1.), 1.)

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
        phenos = pd.DataFrame({"Taxa": ids, "Length": np.repeat(np.arange(30), 2),
                               "Mass": [0, 1] * 30, "Angle": 1})
        loci = [dict(Trait=t, QTL_ID=s, Rep_SNP=s, CHR=1, Min_P="1e-10", Rep_BP=bp)
                for t, s, bp in [("Length", "A", 10), ("Length", "B", 2000000),
                                 ("Mass", "A", 10), ("Angle", "A", 10)]]
        with TemporaryDirectory() as tmp:
            for selected in [loci, []]:
                root = Path(tmp) / ("loci" if selected else "empty")
                root.mkdir()
                module.score_traits(selected, [], [], phenos, meta, genotypes,
                                    {"A": ("A", "A"), "B": ("B", "G")}, root,
                                    [("Length", "Length", 1), ("Mass", "Mass", 1), ("Angle", "Angle", -1)], workers=3)
                audit = pd.read_csv(root / "Pyramiding_5Fold_CV_Audit.tsv", sep="\t", index_col="Trait")
                scores = pd.read_csv(root / "Elite_Allele_Pyramiding_Accessions.tsv", sep="\t")
                self.assertEqual(len(audit), 3)
                self.assertTrue((scores.Composite_N_Traits == int(bool(selected))).all())
                if selected:
                    self.assertEqual(audit.at["Length", "Status"], "CONSTANT_SCORE_OR_PHENOTYPE")
                    self.assertEqual(audit.at["Angle", "Status"], "CONSTANT_SCORE_OR_PHENOTYPE")
                    self.assertEqual(audit.at["Mass", "CV5_Status"], "OK")
                    self.assertEqual(audit.at["Mass", "CV5_Signed_R2"], 1)
                else:
                    self.assertTrue(audit.CV5_Signed_R2.isna().all())
                    self.assertTrue(scores.Composite_Elite_Index.isna().all())
