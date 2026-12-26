"""Check missing evidence and repeated genes in the Stage 12 figures."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


PLOT = Path(__file__).resolve().parents[1] / "workflow/scripts/stage12/plot_publication_figures.R"


@unittest.skipUnless(shutil.which("Rscript"), "requires Rscript")
class TestStage12Figures(unittest.TestCase):
    def setUp(self):
        check = 'quit(status=as.integer(!all(sapply(c("data.table","ggplot2"), requireNamespace, quietly=TRUE))))'
        if subprocess.run(["Rscript", "-e", check]).returncode:
            self.skipTest("requires data.table and ggplot2")

    @unittest.skipUnless(shutil.which("pdftotext"), "requires pdftotext")
    def test_same_gene_in_multiple_intervals_is_separate_and_all_pages_are_exported(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            q = ["QTL_ID\tStart\tEnd\tN_CampA\tN_CampB\tEvidence_Tier\tQC_Flag\tCHR"]
            g = ["QTL_ID\tKnown_Symbol\tGene_ID\tEvidence_Dimensions_Met\tMax_PIP\tMAGMA_P"]
            h = ["QTL_ID\tGene_ID\tMean_Trait\tSubpop_Stratum\tHap_Group\tN"]
            for i in range(1, 25):
                q.append(f"Region{i:02d}\t100\t200\t2\t1\tTier 1\tPASS\t{1 + (i - 1) % 12}")
                g.append(f"Region{i:02d}\tSymbol\tG0001\t1\t0.2\t0.01")
                h.append(f"Region{i:02d}\tG0001\t{-i}\tAll\tHap_A\t14")
            for name, lines in (("q", q), ("g", g), ("h", h)):
                (d / name).write_text("\n".join(lines) + "\n")
            trait = "Weight_" + "Environment_" * 6 + "Year2026"
            subprocess.run(["Rscript", PLOT, "--qtl", "q", "--top-genes", "g", "--hap-strat", "h",
                            "--trait", trait, "--out-dir", "fig"], cwd=d, check=True)
            for number in (2, 3):
                pdf, = (d / "fig").glob(f"Fig{number}_*.pdf")
                text = subprocess.check_output(["pdftotext", str(pdf), "-"], text=True)
                for i in range(1, 25):
                    self.assertIn(f"Region{i:02d}", text)
                self.assertEqual(text.count("G0001"), 24)
                self.assertIn("Year2026", text)
                self.assertGreater(text.count("\f"), 1)
                self.assertTrue(pdf.with_suffix(".png").is_file())

    @unittest.skipUnless(shutil.which("pdftotext"), "requires pdftotext")
    def test_fig2_axis_uses_configured_dimensions_even_when_no_gene_meets_them_all(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            header = "QTL_ID\tKnown_Symbol\tGene_ID\tEvidence_Dimensions_Met\tMax_PIP\tMAGMA_P\n"
            (d / "g").write_text(header + "q\t-\tG\t1\t0.1\t0.05\n")
            cmd = ["Rscript", PLOT, "--top-genes", "g", "--figure", "2", "--evidence-dimensions"]
            for n in ("3", "4"):
                subprocess.run([*cmd, n, "--out-dir", n], cwd=d, check=True)
                pdf, = (d / n).glob("Fig2_*.pdf")
                text = subprocess.check_output(["pdftotext", "-layout", pdf, "-"], text=True)
                self.assertIn(f"out of {n}", text)
                ticks = " ".join(map(str, range(int(n) + 1)))
                self.assertIn(ticks, [" ".join(line.split()) for line in text.splitlines()])
            (d / "g").write_text(header + "q\t-\tG\t4\t0.1\t0.05\n")
            bad = subprocess.run([*cmd, "3", "--out-dir", "invalid"], cwd=d, text=True, capture_output=True)
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("Score outside configured evidence range", bad.stderr)

    def test_missing_pip(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "q").write_text("QTL_ID\tStart\tEnd\tN_CampA\tN_CampB\tEvidence_Tier\tQC_Flag\tCHR\n"
                                 "q\t1\t200\t2\t1\tTier 1\tPASS\t1\n")
            (d / "g").write_text("QTL_ID\tKnown_Symbol\tGene_ID\tEvidence_Dimensions_Met\tMax_PIP\tMAGMA_P\n"
                                 "q\t-\tG\t1\tNA\tNA\n")
            (d / "h").write_text("QTL_ID\tGene_ID\tMean_Trait\tSubpop_Stratum\tHap_Group\nq\tG\t4\tAll\tH1\n")
            subprocess.run(["Rscript", PLOT, "--qtl", "q", "--top-genes", "g", "--hap-strat", "h",
                            "--out-dir", "fig"], cwd=d, check=True)
            subprocess.run(["Rscript", PLOT, "--top-genes", "g", "--figure", "2",
                            "--out-dir", "isolated"], cwd=d, check=True)
            outputs = [p.name for p in (d / "isolated").iterdir()]
            self.assertEqual(len(outputs), 2)
            self.assertTrue(all(name.startswith("Fig2_") for name in outputs))
            for ext in ("pdf", "png"):
                files = list((d / "fig").glob("*." + ext))
                self.assertEqual(len(files), 3)
                self.assertTrue(all(f.stat().st_size > 0 for f in files))
