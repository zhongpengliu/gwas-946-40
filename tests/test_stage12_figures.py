"""Regression for NA PIPs and missing MAGMA P values in the Stage 12 R figure."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


PLOT = Path(__file__).resolve().parents[1] / "workflow/scripts/stage12/plot_publication_figures.R"


@unittest.skipUnless(shutil.which("Rscript"), "requires Rscript")
class TestMissingPIP(unittest.TestCase):
    def test_missing_pip(self):
        check = 'quit(status=as.integer(!all(sapply(c("data.table","ggplot2","gridExtra"), requireNamespace, quietly=TRUE))))'
        if subprocess.run(["Rscript", "-e", check]).returncode:
            self.skipTest("requires data.table, ggplot2 and gridExtra")
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "q").write_text("QTL_ID\tStart\tEnd\tN_CampA\tN_CampB\tEvidence_Tier\tQC_Flag\tCHR\n"
                                 "q\t1\t200\t2\t1\tTier 1\tPASS\t1\n")
            (d / "g").write_text("QTL_ID\tKnown_Symbol\tGene_ID\tEvidence_Dimensions_Met\tMax_PIP\tMAGMA_P\n"
                                 "q\t-\tG\t1\tNA\tNA\n")
            (d / "h").write_text("QTL_ID\tGene_ID\tMean_Trait\tSubpop_Stratum\tHap_Group\nq\tG\t4\tAll\tH1\n")
            subprocess.run(["Rscript", PLOT, "--qtl", "q", "--top-genes", "g", "--hap-strat", "h",
                            "--out-dir", "fig"], cwd=d, check=True)
            for ext in ("pdf", "png"):
                files = list((d / "fig").glob("*." + ext))
                self.assertEqual(len(files), 3)
                self.assertTrue(all(f.stat().st_size > 0 for f in files))
