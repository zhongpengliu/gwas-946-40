"""Exercise Stage 05 CLI adapters with actual XLSX and CSV fixtures."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from openpyxl import Workbook


SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts/stage05"


class MultiLocusAdapters(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        (self.work / "panel.bim").write_text("1 x 0 100 A T\n1 y 0 200 G A\n")
        (self.work / "qc.json").write_text(json.dumps({
            "bonf_p": 0.025, "bonf_alpha": 0.05, "n_snps_M": 2, "panel30k_snps": 2,
        }))

    def adapter(self, model, *options, reject=False):
        if model == "farmcpu":
            args = ["T.FarmCPU.csv", "panel.bim", "qc.json", "sig", "audit"]
        else:
            args = ["--bim", "panel.bim", "--out-sig", "sig", "--out-manht", "manht",
                    "--out-audit", "audit", *options]
        result = subprocess.run([sys.executable, SCRIPTS / f"standardize_{model}.py", *args],
                                cwd=self.work, text=True, capture_output=True)
        if reject:
            self.assertNotEqual(result.returncode, 0)
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.work / "sig").open() as fh:
            return list(csv.DictReader(fh, delimiter="\t")), json.loads((self.work / "audit").read_text())

    def fast3(self, sheet="result.Q", p="P value", reject=False):
        wb = Workbook()
        ws = wb.active
        ws.title = sheet
        ws.append(["MarkerID", "Chromosome", "Position (bp)", "LOD", p])
        ws.append(["x", 1, 100, 0.1, 0.999])
        ws.append(["y", 1, 200, 4, 0.00001])
        wb.save(self.work / "result.xlsx")
        (self.work / "midresult.csv").write_text("MarkerID,CHR,POS,pval\nx,1,100,0.999\n")
        return self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", reject=reject)

    def test_fast3_exact_p_and_lod(self):
        rows, audit = self.fast3()
        self.assertEqual(audit["n_below_lod"], 1)
        self.assertEqual([r["SNP"] for r in rows], ["y"])
        self.assertAlmostEqual(float(rows[0]["P"]), 1e-5)
        rows, _ = self.fast3(p="Other")
        self.assertEqual(rows[0]["P"], "NA")

    def test_fast3_rejects_other_sheet_and_ambiguous_files(self):
        self.fast3(sheet="result.QE", reject=True)
        (self.work / "old_result.xlsx").touch()
        self.fast3(reject=True)

    def test_blup_filters_by_configured_lod(self):
        (self.work / "intermediate.csv").write_text("RS#,Chromosome,Position,-log10(P)\nx,1,100,0.4\n")
        (self.work / "final_results.csv").write_text(
            "RS#,Chromosome,Position,QTN effect,LOD score\nx,1,100,0.3,3\ny,1,200,1,4\n")
        rows, audit = self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3.5")
        self.assertEqual(audit["n_sig"], 1)
        self.assertEqual((rows[0]["SNP"], rows[0]["P"]), ("y", "NA"))
        self.assertAlmostEqual(float((self.work / "manht").read_text().split()[-1]), 10 ** -0.4)

    def test_blink_uses_panel_not_output_count(self):
        options = ("--raw", ".", "--trait", "T", "--qc-json", "qc.json")
        raw = self.work / "GAPIT.Association.GWAS_Results.BLINK.T(Kansas).csv"
        raw.write_text("SNP,Chromosome,Position,P.value\nx,1,100,0.04\n")
        rows, audit = self.adapter("blink", *options)
        self.assertEqual(rows, [])
        self.assertEqual(audit["bonf_30k"], 0.025)
        self.assertEqual(audit["n_valid"], 1)
        (self.work / "GAPIT.Association.GWAS_Results.BLINK.T(NYC).csv").write_text(raw.read_text())
        rows, audit = self.adapter("blink", *options)
        self.assertEqual(audit["selection"], "Kansas")
        raw.unlink()
        self.adapter("blink", *options, reject=True)

    def test_farmcpu_negative_p_and_conflicting_coordinates(self):
        path = self.work / "T.FarmCPU.csv"
        header = "SNP,CHROM,POS,Effect,SE,T.FarmCPU\n"
        for record in ("x,1,100,1,0.2,-0.2", "x,2,200,1,0.2,0.01"):
            path.write_text(header + record + "\n")
            self.adapter("farmcpu", reject=True)
        path.write_text(header + "x,1,100,1,0.2,0.01\n")
        rows, _ = self.adapter("farmcpu")
        self.assertEqual((rows[0]["A1"], rows[0]["A2"]), ("A", "T"))

    def test_farmcpu_reversed_alleles(self):
        path = self.work / "T.FarmCPU.csv"
        path.write_text("SNP,CHROM,POS,REF,ALT,Effect,SE,T.FarmCPU\nx,1,100,A,T,1,0.2,0.01\n")
        rows, audit = self.adapter("farmcpu")
        self.assertEqual((rows[0]["A1"], float(rows[0]["BETA"])), ("A", -1))
        self.assertEqual(audit["n_flipped"], 1)
