"""Verify that CMplot axis labels fit inside both PNG images."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


PLOT = Path(__file__).resolve().parents[1] / "workflow/scripts/stage04/gwas_plot_and_sig.R"


@unittest.skipUnless(shutil.which("Rscript"), "requires Rscript")
class ScanPlotTest(unittest.TestCase):
    def test_axis_labels_clear_all_four_edges(self):
        try:
            from PIL import Image
        except ImportError:
            self.skipTest("requires Pillow")
        check = 'quit(status=as.integer(!all(sapply(c("data.table","CMplot"), requireNamespace, quietly=TRUE))))'
        if subprocess.run(["Rscript", "-e", check]).returncode:
            self.skipTest("requires data.table and CMplot")
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            with (d / "scan.tsv").open("w") as out:
                out.write("SNP\tCHR\tBP\tP\n")
                for i in range(1200):
                    p = 1e-12 if i == 30 else (i + 1) / 1201
                    out.write(f"s{i}\t{i // 100 + 1}\t{1000 + i % 100}\t{p}\n")
            subprocess.run(["Rscript", PLOT, "scan.tsv", "scan", "1e-8", "1e-6"], cwd=d, check=True)
            for panel in ("manhattan", "qq"):
                with Image.open(d / f"scan_{panel}.png") as image:
                    white = Image.new("RGBA", image.size, "white")
                    gray = Image.alpha_composite(white, image.convert("RGBA")).convert("L")
                    box = gray.point(lambda x: 255 if x < 175 else 0).getbbox()
                    self.assertIsNotNone(box)
                    left, top, right, bottom = box
                    self.assertGreater(min(left, top, image.width - right, image.height - bottom), 3, panel)
