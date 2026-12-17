"""Stage 06 contracts, isolated fixtures and failure paths."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from workflow.scripts.stage06 import standardize_fast3_qei as qei
from workflow.scripts.stage06 import standardize_remmax as remmax

from workflow.scripts.stage08 import build_qtl_consensus as consensus

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts/stage06"


class Stage06Tests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.panel = self.d / "panel.bim"
        self.panel.write_text("1 x 0 100 A T\n1 y 0 200 A T\n2 z 0 300 G C\n")
        (self.d / "panel.fam").write_text("F s2 0 0 0 -9\nF s1 0 0 0 -9\nF s3 0 0 0 -9\n")
        (self.d / "traits").write_text("Taxa\tt\te\ns1\tNA\t2\ns2\t-3\t1\ns3\t4\t3\n")

    def call(self, script, *args, ok=True):
        result = subprocess.run([sys.executable, "-B", SCRIPTS / script, *args],
                                cwd=self.d, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode == 0, ok, result.stderr)
        return result

    def test_random_pairs_hash_independent_and_unique(self):
        code = """
import numpy as np, random_pair
np.random.seed(2026)
for fn, name in [(random_pair.random_pair, 'AA'), (random_pair.random_pairAD, 'AD')]:
    pairs = fn(200, name, 3000, 500)
    assert len(set(map(tuple, pairs))) == 3000
    assert np.all(pairs[:,0] < pairs[:,1]) if name == 'AA' else np.all(pairs[:,0] != pairs[:,1])
"""
        draws = []
        for seed in ("12", "49"):
            env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONPATH=str(SCRIPTS))
            subprocess.run([sys.executable, "-B", "-c", code], cwd=self.d, env=env, check=True, timeout=30)
            draws.append([(self.d / method).read_bytes() for method in ("AA", "AD")])
        self.assertEqual(draws[0], draws[1])

    def test_complete_case_alignment(self):
        self.call("prep_remmax_pheno.py", "panel.fam", "traits", "t", "phe", "--keep", "keep")
        self.assertEqual((self.d / "phe").read_text(), "F\ts2\t1\t-3\nF\ts3\t1\t4\n")
        self.assertEqual((self.d / "keep").read_text(), "F\ts2\nF\ts3\n")

    @unittest.skipUnless(shutil.which("plink"), "PLINK not installed")
    def test_gmat_runner_real_plink_and_early_exit(self):
        # Run the actual PLINK subset with a stubbed external GMAT function.
        from workflow.scripts.stage06 import run_remmax_epiAA as runner
        (self.d / "panel.bed").write_bytes(b"\x6c\x1b\x01\x30\x03\x30")
        self.call("prep_remmax_pheno.py", "panel.fam", "traits", "t", "phe", "--keep", "keep")
        args = ["runner", str(self.d / "panel"), str(self.d / "phe"), str(self.d / "raw/epiAA"),
                "1e-5", "--keep", str(self.d / "keep"), "--plink", shutil.which("plink")]
        with patch.object(sys, "argv", args), patch.object(runner, "run_scan", side_effect=SystemExit(0)) as stub:
            with self.assertRaisesRegex(RuntimeError, "exited early"):
                runner.main()
            stub.assert_called_once()
            self.assertNotEqual(Path(stub.call_args.args[0]).parent.parent, self.d / "raw")

    def test_annotated_exact_p_only_and_upper_bound(self):
        (self.d / "fit.log").write_text("INFO:root:Variances converged.\n")
        (self.d / "epiAA").write_text("snp_0 snp_1 p\n" + "0 1 1e-10\n" * 100)
        ann = self.d / "epiAA.anno"
        header = "snp_0 snp0_chr snp0_ID snp0_bp snp_1 snp1_chr snp1_ID snp1_bp p_app p\n"
        ann.write_text(header + "0 1 x 100 1 1 y 200 1e-8 0.02\n")
        args = ("--raw-dir", ".", "--bim-30k", "panel.bim", "--fit-log", "fit.log",
                "--out-tsv", "pairs", "--out-audit", "audit")
        self.call("standardize_remmax.py", *args)
        with (self.d / "pairs").open() as fh:
            row, = csv.DictReader(fh, delimiter="\t")
        self.assertEqual((row["SNP1"], row["CHR1"], row["BP2"]), ("x", "1", "200"))
        self.assertAlmostEqual(float(row["BH_FDR_FullSet"]), 0.06)
        self.assertEqual(row["SIG_BH_FDR"], "No")
        self.assertEqual(row["VARIANCE_FIT"], "CONVERGED")
        pair, = consensus.load_remmax(self.d / "pairs")
        self.assertEqual((pair["SNP1"], pair["BP2"]), ("x", 200))
        corrupt = (self.d / "pairs").read_text().replace("0.02", "-0.02")
        (self.d / "pairs").write_text(corrupt)
        with self.assertRaises(ValueError):
            consensus.load_remmax(self.d / "pairs")
        ann.write_text(header)
        self.call("standardize_remmax.py", *args)
        self.assertEqual(json.loads((self.d / "audit").read_text())["status"], "NO_REPORTED_PAIRS")
        ann.unlink()
        self.call("standardize_remmax.py", *args, ok=False)

    def test_unconfirmed_fit_retains_diagnostic_values_without_significance(self):
        header = "SNP1 CHR1 BP1 SNP2 CHR2 BP2 P\n"
        for msg, expected in [("INFO:root:Variances not converged.\n", "NOT_CONVERGED"),
                              ("no verdict\n", "UNVERIFIED"),
                              ("Variances not converged.\nVariances converged.\n", "UNVERIFIED")]:
            with self.subTest(msg=msg):
                (self.d / "raw.anno").write_text(header + "x 1 100 y 1 200 1e-15\n")
                (self.d / "fit.log").write_text(msg)
                self.call("standardize_remmax.py", "--annotated", "raw.anno", "--bim-30k", "panel.bim",
                          "--fit-log", "fit.log", "--out-tsv", "pairs", "--out-audit", "audit")
                audit = json.loads((self.d / "audit").read_text())
                self.assertEqual((audit["variance_fit"], audit["status"]), (expected, expected))
                self.assertIsNone(audit["n_sig_bonf"])
                with (self.d / "pairs").open() as f:
                    row, = csv.DictReader(f, delimiter="\t")
                self.assertEqual(float(row["P"]), 1e-15)
                self.assertEqual(row["VARIANCE_FIT"], expected)
                self.assertEqual([row[k] for k in ("SIG_BONF", "SIG_BH_FDR", "EXPLORATORY_1E8")], ["NA"]*3)

    def test_bad_pairs_rejected(self):
        ann = self.d / "epiAA.anno"
        panel = remmax.read_panel(self.panel)
        head = "SNP1 CHR1 BP1 SNP2 CHR2 BP2 P\n"
        for value in ("", head.replace(" P", " p_app"), head + "x 1 100 y 1 200 -1",
                      head + "x 1 100 y 1 200 nan", head + "x 1 101 y 1 200 1e-8",
                      head + "x 1 100 x 1 100 1e-8",
                      head + "x 1 100 y 1 200 1e-8\ny 1 200 x 1 100 1e-8"):
            ann.write_text(value)
            with self.subTest(value=value), self.assertRaises(ValueError):
                remmax.read_pairs(ann, panel)

    def test_bpea_isolated_failure_missing_invalid_and_zero_hits(self):
        (self.d / "stale.intervals.tsv").write_text("CHR\tSTART\tEND\n1\t20\t40\n")
        exe = self.d / "bpea"
        args = ("--bin", str(exe), "--bfile", "panel", "--gwas", "gwas", "--gff", "annotations",
                "--threads", "1", "--p1", "1e-5", "--intervals", "intervals.tsv", "--audit", "audit")
        valid = "CHROM\tSTART_BP\tEND_BP\n"
        for content, rc, ok in [(valid, 1, False), (None, 0, False), ("broken\n", 0, False),
                                (valid + "1\t100\t2\n", 0, False), (valid, 0, True)]:
            exe.write_text(f"#!{sys.executable}\nimport sys, pathlib\n"
                           f"data = {content!r}\n"
                           "if data is not None: pathlib.Path(sys.argv[sys.argv.index('-p')+1] + '.intervals.tsv').write_text(data)\n"
                           f"sys.exit({rc})\n")
            exe.chmod(0o700)
            self.call("run_bpea.py", *args, ok=ok)
            self.assertEqual((self.d / "audit").exists(), ok)
        self.assertEqual(json.loads((self.d / "audit").read_text())["status"], "NO_INTERVALS")
        self.assertEqual((self.d / "intervals.tsv").read_text(), "CHR\tSTART\tEND\n")

    def test_bpea_order_and_missing_inputs(self):
        table = self.d / "regions"
        for reader in (consensus.load_bpea, consensus.load_remmax):
            self.assertEqual(reader(""), [])
            with self.assertRaises(FileNotFoundError):
                reader(table)
        table.write_text("BROKEN\n")
        for reader in (consensus.load_bpea, consensus.load_remmax):
            with self.assertRaises(ValueError):
                reader(table)
        rows = ["1\t290\t350", "1\t340\t420", "1\t405\t450", "2\t300\t340"]
        for seq in (rows, reversed(rows)):
            table.write_text("CHR\tSTART\tEND\n" + "\n".join(seq) + "\n")
            self.assertEqual(consensus.load_bpea(table), [(1, 290, 450), (2, 300, 340)])

    def test_qei_workbook_target_and_class_gates(self):
        from openpyxl import Workbook
        wb = Workbook()
        main = wb.active
        main.title = "Joint main"
        sheet = wb.create_sheet("result.QEI")
        for page in (main, sheet):
            page.append(["Marker", "CHR", "Position (bp)", "LOD", "Significance", "P-value"])
            page.append(["x", 1, 100, 5, "***", 0.001])
        sheet.append(["y", 1, 200, 4, "No", 0.99])
        sheet.append(["z", 2, 300, 4, None, None])
        wb.save(self.d / "result.xlsx")
        self.call("standardize_fast3_qei.py", "--outdir", ".", "--bim", "panel.bim",
                  "--target-trait", "t", "--min-lod", "3", "--out-hits", "hits", "--out-audit", "audit")
        hits = self.d / "hits"
        hit, = consensus.load_qei(hits, "t")
        self.assertEqual(hit["SNP"], "x")
        self.assertEqual(consensus.load_qei(hits, "other"), [])
        hits.write_text(hits.read_text().replace("QEI_Sheet", "Joint_Main_Sheet"))
        self.assertEqual(consensus.load_qei(hits, "t"), [])

    def test_qei_environment_and_significance(self):
        for spec in ("t,t", "t,missing", "t,e"):
            self.call("prep_fast3_qei.py", "panel.fam", "traits", spec, "phe.csv", ok=spec == "t,e")
        header = ["Marker", "Chr", "Position (bp)", "LOD", "Significance", "P"]
        row = ["x", "1", "100", "5", "Yes", "0.001"]
        sheets = {"Joint main": [header, row], "result.QEI": [header, row, row[:4]+["No", "0.001"],
                                                              row[:5]+["0.99"], row[:3]+["1", "*", "0.001"]]}
        _, records = qei.extract(sheets, 3)
        self.assertEqual([r[-1] for r in records], [True, False, False, False])
        qei.validate_markers(records, self.panel)
        self.panel.write_text("1 x 0 102 A T\n")
        with self.assertRaises(ValueError):
            qei.validate_markers(records, self.panel)
        with self.assertRaises(ValueError):
            qei.extract({"Joint main": [header, row]}, 3)


if __name__ == "__main__":
    unittest.main()
