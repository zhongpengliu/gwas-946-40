"""Regression checks for direct model-lead support and the primary-model threshold."""
import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/stage08/build_qtl_consensus.py"
HDR = "SNP\tCHR\tBP\tP\tMODEL\tSTAT\n"
GEMMA = "x\t1\t200000\t1e-10\tgemma_lmm\t6\n"
BLINK = "y\t1\t590000\t1e-8\tblink\tNA\n"
PLINK = shutil.which("plink1.9") or shutil.which("plink")


class ConsensusTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.tmp = Path(temp.name)
        self.config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        self.config["runtime"]["host_plink"] = str(self.tmp / "missing_plink")
        (self.tmp / "qc").write_text('{"bonf_p":5e-8,"p_eff":1e-7,"n_snps_M":1000000}')
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n"
                                        "x\t10\t0.01\t0.1\ny\t20\t0.02\t0.2\n")
        (self.tmp / "geno.bim").write_text("1 x 0 200000 A T\n1 y 0 590000 A G\n")

    def run_case(self, a=GEMMA, b=BLINK):
        (self.tmp / "a").write_text(HDR + a)
        (self.tmp / "b").write_text(HDR + b)
        (self.tmp / "cfg").write_text(yaml.safe_dump(self.config))
        subprocess.run([sys.executable, str(SCRIPT), "--config", "cfg", "--qc-json", "qc",
                        "--var-stats", "stats", "--bfile", "geno", "--camp-a-sigs", "a",
                        "--camp-b-sigs", "b", "--out-master", "master", "--out-windows", "win",
                        "--out-bed", "intervals", "--out-epi-pairs", "epi", "--out-env-peaks", "env"],
                       cwd=self.tmp, stdout=subprocess.PIPE, check=True)
        with (self.tmp / "master").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        return rows[0]

    def test_390kb_and_failed_ld_cannot_promote(self):
        q = self.run_case()
        self.assertEqual(q["Regional_Tier"], "Tier 1")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")
        self.assertEqual(q["N_Linked_CampB"], "0")
        self.assertIn("blink:NA", q["Model_Lead_r2"])
        self.assertEqual(q["Pass_StudyWide_Bonf"], "Yes")

    def test_same_lead_and_lod_only_count_once(self):
        b = "x\t1\t200000\tNA\tblupmrllm\t8\n"
        q = self.run_case(b=b * 2)
        self.assertEqual(q["Evidence_Tier"], "Tier 1")
        self.assertEqual(q["N_Linked_CampB"], "1")
        self.assertEqual(q["CampA_Bonf_Models"], "gemma_lmm")

    def test_same_identifier_with_wrong_coordinate_is_unresolved(self):
        q = self.run_case(b=BLINK.replace("y\t", "x\t"))
        self.assertEqual(q["Evidence_Tier"], "Tier 2")
        self.assertEqual(q["N_Linked_CampB"], "0")

    def test_bonferroni_reference_is_primary_model_only(self):
        a = GEMMA.replace("1e-10", "1e-8") + GEMMA.replace("gemma_lmm", "emmax")
        q = self.run_case(a=a, b="")
        self.assertEqual(q["Pass_StudyWide_Bonf"], "No")
        self.assertEqual(float(q["Primary_Model_Min_P"]), 1e-8)
        self.assertEqual(q["N_Linked_CampA_Bonf"], "2")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")

    def test_three_single_locus_models_must_also_agree(self):
        a = GEMMA + GEMMA.replace("gemma_lmm", "emmax")
        third = GEMMA.replace("gemma_lmm", "rmvp_mlm").replace("1e-10", "2e-10")
        self.assertEqual(self.run_case(a=a + third, b="")["Evidence_Tier"], "Tier 1")
        q = self.run_case(a=a + third.replace("x\t1\t200000", "y\t1\t590000"), b="")
        self.assertEqual(q["N_CampA_Bonf"], "3")
        self.assertEqual(q["N_Linked_CampA_Bonf"], "2")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")

    def test_missing_representative_qc_blocks_tier1(self):
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n")
        q = self.run_case(b=BLINK.replace("y\t1\t590000", "x\t1\t200000"))
        self.assertIn("WARN_MissingVariantQC", q["QC_Flag"])
        self.assertEqual(q["Evidence_Tier"], "Tier 3")
        self.assertEqual(q["Lead_F_MISS"], "NA")

    def test_missing_primary_p_does_not_support_tier1(self):
        q = self.run_case(a=GEMMA.replace("1e-10", "NA"))
        self.assertEqual(q["Pass_StudyWide_Bonf"], "NA")
        self.assertEqual(q["N_CampA"], "0")
        self.assertEqual(q["Evidence_Tier"], "Tier 3")

    @unittest.skipUnless(PLINK, "needs PLINK 1.9")
    def test_real_ld_distinguishes_linked_and_unlinked_models(self):
        self.config["runtime"]["host_plink"] = PLINK
        (self.tmp / "tiny.map").write_text("1 x 0 200000\n1 y 0 590000\n")
        for linked, tier in ((True, "Tier 1"), (False, "Tier 2")):
            rows = []
            for i in range(40):
                allele1 = "A" if i % 2 else "T"
                allele2 = allele1 if linked else ("A" if i % 4 < 2 else "G")
                rows.append(f"F{i} I{i} 0 0 0 -9 {allele1} {allele1} {allele2} {allele2}\n")
            (self.tmp / "tiny.ped").write_text("".join(rows))
            subprocess.run([PLINK, "--file", "tiny", "--make-bed", "--out", "geno"],
                           check=True, cwd=self.tmp, stdout=subprocess.PIPE)
            q = self.run_case()
            self.assertEqual(q["Evidence_Tier"], tier)
            self.assertEqual(q["N_Linked_CampB"], str(int(linked)))
            self.assertNotIn("NA", q["Model_Lead_r2"])
