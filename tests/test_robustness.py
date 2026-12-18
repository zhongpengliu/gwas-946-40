"""Regression tests for the fixed-representative Tier 1 audit."""
from __future__ import annotations

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from workflow.scripts.stage14 import audit_robustness as audit


def region(**changes):
    row = dict(
        Trait="trait1", QTL_ID="QTL1", Rep_SNP="rs1", QC_Flag="PASS",
        Regional_Tier="Tier 1", Evidence_Tier="Tier 1", Tier1_Min_Lead_r2="0.6",
        CampA_Models="gemma_lmm", CampA_Bonf_Models="gemma_lmm",
        CampA_Peff_Models="gemma_lmm", CampB_Models="blink",
        Model_Lead_r2="blink:0.6; gemma_lmm:1",
    )
    row.update(changes)
    return row


class SensitivityTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.master = Path(tmp.name) / "master.tsv"
        self.qc = Path(tmp.name) / "lambda.tsv"
        self.out = Path(tmp.name) / "subdir" / "audit.tsv"
        self.qc.write_text(
            f"Model\tTrait\tCount_Match\t{audit.LAMBDA_GATE}\n"
            "gemma_lmm\ttrait1\tPASS\tPASS\n"
            "emmax\ttrait1\tWARN_COUNT\tPASS\n"
            "rmvp_mlm\ttrait1\tPASS\tWARN_LAMBDA\n"
        )

    def audit_rows(self, *rows):
        with self.master.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, audit.REQUIRED, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        audit.run(self.master, self.qc, self.out)
        with self.out.open(newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            self.assertEqual(reader.fieldnames, audit.AUDIT_COLUMNS)
            return list(reader)

    def test_direct_support_boundaries_and_missing_qc(self):
        a, b = self.audit_rows(region(), region(Trait="trait2", Model_Lead_r2="blink:0.8; gemma_lmm:1"))
        parallel = self.out.with_name("parallel.tsv")
        audit.run(self.master, self.qc, parallel, workers=2)
        self.assertEqual(parallel.read_bytes(), self.out.read_bytes())
        self.assertEqual(a["Tier1_Retained_Strict_r2"], "No")
        self.assertEqual(a["Tier1_Lost_If_Omitted"], "blink,gemma_lmm")
        self.assertEqual(a["Tier1_Retained_CampA_QC"], "Yes")
        self.assertEqual(b["Tier1_Retained_Strict_r2"], "Yes")
        self.assertEqual(b["CampA_QC_Missing_Models"], "gemma_lmm")
        self.assertEqual(b["Tier1_Retained_CampA_QC"], "No")

    def test_three_bonferroni_without_camp_b(self):
        models = "gemma_lmm,emmax,rmvp_mlm,emmax_cov"
        result, = self.audit_rows(region(
            CampA_Models=models, CampA_Bonf_Models=models, CampA_Peff_Models=models,
            CampB_Models="None", Model_Lead_r2="; ".join(m + ":1" for m in models.split(",")),
        ))
        self.assertEqual(result["Tier1_Retained_All_Single_Omissions"], "Yes")
        self.assertEqual(result["Tier1_Retained_CampA_QC"], "No")
        self.assertEqual(result["CampA_QC_Warn_Models"], "emmax,rmvp_mlm")
        self.assertEqual(result["CampA_QC_Missing_Models"], "emmax_cov")

    def test_two_peff_and_camp_b(self):
        result, = self.audit_rows(region(
            CampA_Models="gemma_lmm,emmax", CampA_Bonf_Models="None",
            CampA_Peff_Models="gemma_lmm,emmax", Model_Lead_r2="blink:1; gemma_lmm:1; emmax:1",
        ))
        self.assertEqual(result["Tier1_Lost_If_Omitted"], "blink,emmax,gemma_lmm")
        self.assertEqual(result["Tier1_Retained_CampA_QC"], "No")

    def test_demoted_and_missing_ld(self):
        result, = self.audit_rows(region(Evidence_Tier="Tier 2", Model_Lead_r2="blink:NA; gemma_lmm:1"))
        self.assertEqual(result["Tier_Changed"], "Yes")
        self.assertEqual(result["Missing_Lead_LD_Models"], "blink")
        self.assertEqual(result["Tier1_Retained_Strict_r2"], "NA")
        self.assertEqual(result["Supporting_Models"], "gemma_lmm")

    def test_flagged_region_remains_ineligible(self):
        result, = self.audit_rows(region(
            QC_Flag="WARN_InterChrLD", Evidence_Tier="Tier 3", Regional_Tier="Tier 3",
        ))
        self.assertEqual(result["Tier_Changed"], "No")
        self.assertEqual(result["Tier1_Retained_CampA_QC"], "NA")

    def test_empty_and_stale_schema(self):
        self.assertEqual(self.audit_rows(), [])
        self.master.write_text("Trait\tQTL_ID\tEvidence_Tier\n")
        with self.assertRaisesRegex(ValueError, "missing required columns"):
            audit.run(self.master, self.qc, self.out)

    def test_reject_inconsistent_tier_or_corrupt_input(self):
        for row in (region(QC_Flag="WARN"), region(Model_Lead_r2="blink:0.59; gemma_lmm:1"),
                    region(Model_Lead_r2="gemma_lmm:1"), region(Model_Lead_r2="blink:nan; gemma_lmm:1")):
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.audit_rows(row)


if __name__ == "__main__":
    unittest.main()
