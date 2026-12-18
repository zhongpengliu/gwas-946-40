"""Regression checks for shared-region sign summaries and pairwise sample counts."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from workflow.scripts.downstream import shared_regions as shared


class TestSharedRegions(unittest.TestCase):
    reference = ("1", "100", ("A", "T"))
    region = dict(Hotspot_ID="H", CHR="1", Start="1", End="200", Traits_Raw="X; Y",
                  N_Traits="2", N_Trait_Families="2", Trait_Families="X; Y",
                  Known_Genes_In_Hotspot="-", Novel_Star_TierA_In_Hotspot="-")
    row = dict(CHR="1", BP="100", A1="A", A2="T", BETA="1", SE=".1", P="1e-20")

    def summarize(self, other, families="2", n_tests=2):
        effects = {("X", "S"): shared.harmonize_effect(self.row, self.reference)}
        if other is not None:
            effects["Y", "S"] = shared.harmonize_effect(dict(self.row, **other), self.reference)
        h = dict(self.region, N_Trait_Families=families)
        return shared.summarize_anchor(h, ["X", "Y"], "S", self.reference, effects, n_tests)

    def test_missing_or_weak_evidence(self):
        for other, valid in [(None, 1), (dict(BETA="-.001", SE="1", P=".9992"), 2)]:
            with self.subTest(other=other):
                result = self.summarize(other)
                self.assertEqual(result["N_Valid_Traits"], valid)
                self.assertEqual(result["N_Supported_Traits"], 1)
                self.assertEqual(result["Pleiotropy_Pattern"], "Unresolved")
                self.assertEqual(result["Negative_BETA_Traits"], "-")

    def test_allele_alignment_and_opposite_signs(self):
        result = self.summarize(dict(A1="T", A2="A", BETA="-1"))
        self.assertEqual(result["Pleiotropy_Pattern"], "Same_Sign")
        self.assertIn("Y:FLIPPED", result["Full_Effect_Details"])
        self.assertEqual(self.summarize(dict(BETA="-1"))["Pleiotropy_Pattern"], "Opposite_Signs")

    def test_invalid_stats_or_reference(self):
        for other in [dict(A2="G"), dict(BP="101"), dict(SE="0"), dict(P="nan"), dict(BETA="inf")]:
            with self.subTest(other=other):
                result = self.summarize(other)
                self.assertEqual(result["N_Valid_Traits"], 1)
                self.assertEqual(result["Pleiotropy_Pattern"], "Unresolved")

    def test_overlapping_definitions_and_planned_multiplicity(self):
        self.assertEqual(self.summarize({}, families="1")["Pleiotropy_Pattern"], "Unresolved")
        result = self.summarize(dict(BETA=".23", P=".02"), n_tests=4)
        self.assertEqual(result["N_Valid_Traits"], 2)
        self.assertEqual(result["Pleiotropy_Pattern"], "Unresolved")

    @patch("matplotlib.figure.Figure.savefig")
    def test_outputs_from_standardized_tsv(self, savefig):
        with TemporaryDirectory() as work:
            root = Path(work)
            qc = root / "panel/Stage01_GenotypeQC"
            phe = root / "output/Stage02_Phenotype"
            std = root / "output/Stage04_SingleLocus_LMM/std"
            for path in [qc, phe, std]:
                path.mkdir(parents=True)
            (root / "config").mkdir()
            (root / "config/config.yaml").write_text(f"panel_dir: {root}/panel\nprefix: test\n")
            (qc / "test.final_clean.bim").write_text("1 S 0 100 A T\n")
            (phe / "traits.clean.tsv").write_text("X\tY\n1\t2\n2\tNA\n3\t4\n")
            for t in ("X", "Y"):
                record = "A\tT\t1" if t == "X" else "T\tA\t-1"
                (std / f"rmvp_mlm.{t}.gwas.tsv").write_text(
                    "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\n"
                    f"S\t1\t100\t{record}\t.1\t1e-20\n")
            needed = {"X": {"S"}, "Y": {"S"}}
            refs = {"S": self.reference}
            self.assertEqual(shared.read_anchor_effects(root, needed, refs),
                             shared.read_anchor_effects(root, needed, refs, workers=2))
            qtl = dict(CHR="1", Start="1", End="200", Trait="X",
                       Rep_SNP="S", Rep_BP="100", Min_P="1e-20")
            shared.build_pleiotropy_synergy_and_corr(
                root, [self.region], [qtl], [{"Trait": "X"}, {"Trait": "Y"}], root, workers=2)
            with (root / "Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv").open() as stream:
                row = next(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual(row["Pleiotropy_Pattern"], "Same_Sign")
                self.assertEqual(row["Effect_Allele_A1"], "A")
                self.assertEqual(row["N_Planned_Tests"], "2")
            with (root / "Phenotype_Pearson_N.tsv").open() as stream:
                counts = next(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual((counts["X"], counts["Y"]), ("3", "2"))


if __name__ == "__main__":
    unittest.main()
