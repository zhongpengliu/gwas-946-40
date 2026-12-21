"""Stage 01/02 contracts and an optional end-to-end lme4 curation regression."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from workflow.scripts.stage01 import align_samples_pre_qc as pre
from workflow.scripts.stage02 import align_curated_phenotypes as align

R_SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/phenotype_curation/compute_multienv_blup.R"


def read(path, delimiter=","):
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


class PhenotypeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.out = self.root / "aligned"
        self.fam = self.root / "clean.fam"
        self.table = self.root / "input.tsv"
        self.herit = self.root / "herit.csv"
        self.fam.write_text("f S2\nf S1\n" + "".join(f"f S{i}\n" for i in range(3, 51)))
        self.table.write_text("Taxa\tA_BLUP\tB\tEnv\nS1\t1.00000001\t3\t4\nS2\t1.00000002\t1\t5\n"
                              + "".join(f"S{i}\t{i}\t{i}\t{i}\n" for i in range(3, 51)))
        self.herit.write_text("output_col,H2\nA_BLUP,0.7111111\n")

    def stage02(self, traits="A_BLUP,B", extra=""):
        args = ["align", "--traits-table", str(self.table), "--heritability-table", str(self.herit),
                "--clean-fam", str(self.fam), "--traits-csv", traits, "--qei-only-csv", extra,
                "--out-dir", str(self.out)]
        with patch.object(sys, "argv", args):
            align.main()
        return json.loads((self.out / "phenotype_audit.json").read_text())

    def test_review_uses_joint_panel_measurements_and_never_changes_data(self):
        self.fam.write_text(self.fam.read_text()+"f S51\nf S52\n")
        self.table.write_text("Taxa\tA_BLUP\tB\tEnv\n"+"".join(
            f"S{i}\t{i}\t{i if i!=30 else 31}\t{3*i+1}\n" for i in range(1,51))
            +"S51\t-9\tNA\t0\nS52\tNA\t5000\tNA\noutside\t133\t255\t-99\n")
        audit = self.stage02(extra="Env")
        pairs = read(self.out/"Trait_Pairs.tsv","\t")
        self.assertEqual(len(pairs),3)
        self.assertEqual((pairs[0]["Trait_A"],pairs[0]["Trait_B"],pairs[0]["N_Joint"],
                          pairs[0]["N_Equal"]),("A_BLUP","B","50","49"))
        self.assertIn("NEAR_IDENTICAL",pairs[0]["Review"])
        self.assertEqual(audit["phenotype_qc_by_trait"]["B"]["n_valid"],51)
        self.assertGreater(audit["phenotype_qc_by_trait"]["B"]["var_y"],1000)
        flagged = read(self.out/"Measurement_Review.tsv","\t")
        self.assertEqual({(r["Taxa"],r["Trait"]) for r in flagged},
                         {("S51","A_BLUP"),("S51","Env"),("S52","B")})
        matrix = read(self.out/"traits.clean.tsv","\t")
        self.assertEqual(matrix[-2]["A_BLUP"],"-9.0")
        self.assertEqual(matrix[-1]["B"],"5000.0")

    def test_review_before_selecting_columns_is_standalone(self):
        self.table.write_text("ID\tOne\tTwo\tOther\n001\t1\t7\tNA\n002\t2\t9\t-9\n"
                              "003\t3\t11\t2\n004\tNA\t13\t2\n005\tNA\t-9\t2\n")
        src = self.table.read_bytes()
        cmd = [sys.executable,str(R_SCRIPT.parents[3]/"gwas.py"),"audit",str(self.table),
               str(self.out),"--missing-code","-9"]
        subprocess.run(cmd,check=True)
        pairs = read(self.out/"Trait_Pairs.tsv","\t")
        self.assertIn("HIGH_CORRELATION",pairs[0]["Review"])
        self.assertIn("LIMITED_OVERLAP",pairs[0]["Review"])
        self.assertEqual(pairs[1]["N_Joint"],"1")
        self.assertEqual(pairs[2]["Pearson_r"],"NA")
        self.assertEqual(self.table.read_bytes(),src)
        self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)
        self.assertFalse((self.out/"traits.clean.tsv").exists())

    def test_heritability_is_keyed_by_column_not_suffix(self):
        self.herit.write_text("output_col,H2,source_type\nB,0.8,BLUP\nA_BLUP,0.5,SingleEnv\n")
        audit = self.stage02()
        self.assertEqual(audit["heritability_by_trait"], {"B": .8, "A_BLUP": .5})
        info = audit["phenotype_qc_by_trait"]
        self.assertEqual(info["B"]["source_type"], "BLUP")
        self.assertEqual(info["A_BLUP"]["source_type"], "SingleEnv")
        self.assertNotEqual(info["A_BLUP"]["H2_status"], "SINGLE_ENV_NA")
        self.herit.write_text("output_col,H2\nB,0.8\n")
        self.assertEqual(self.stage02()["heritability_by_trait"]["B"], .8)

    def test_panel_membership_independent_of_first_trait_missingness(self):
        keep = self.root / "keep"
        keep.write_text("S1\nS2\n")
        result = self.root / "samples"
        args = ["pre", "--traits-table", str(self.table), "--traits-csv", "B", "--keep-samples", str(keep),
                "--out-samples", str(result), "--out-audit", str(self.root / "audit"),
                "--out-completeness", str(self.root / "complete")]
        with patch.object(sys, "argv", args):
            self.table.write_text("Taxa\tB\tEnv\nS1\tNA\t4\nS2\t1\t5\n")
            pre.main()
            self.assertEqual(result.read_text(), "S1\nS2\n")
            for bad in ("S2\t1\t2", "S3\tInf\t1", "S3\tinvalid\t1"):
                self.table.write_text("Taxa\tB\tEnv\nS2\t1\t2\n" + bad + "\n")
                with self.assertRaises(SystemExit):
                    pre.main()

    def test_legacy_precision_and_qei(self):
        audit = self.stage02(extra="Env")
        self.assertEqual(audit["n_traits"], 2)
        self.assertEqual(audit["qei_only_traits"], ["Env"])
        self.assertEqual(audit["heritability_by_trait"], {"A_BLUP": 0.7111111, "B": None})
        self.assertEqual(audit["shift_audit_status"], "NOT_TESTED")
        qc = audit["phenotype_qc_by_trait"]
        self.assertEqual(qc["A_BLUP"]["H2_status"], "LEGACY_UNVERIFIED")
        self.assertEqual(qc["B"]["H2_status"], "SINGLE_ENV_NA")
        self.assertEqual(qc["Env"]["scope"], "QEI_ONLY")
        rows = read(self.out / "traits.clean.tsv", "\t")
        self.assertEqual([r["Taxa"] for r in rows], ["S2", "S1"] + [f"S{i}" for i in range(3, 51)])
        self.assertEqual([float(r["A_BLUP"]) for r in rows[:2]], [1.00000002, 1.00000001])
        self.assertEqual((self.out / "traits_by_name/trait.Env.txt").read_text(),
                         "S2\t5.0\nS1\t4.0\n" + "".join(f"S{i}\t{i}.0\n" for i in range(3, 51)))

    def test_gemma_values_keep_minus_nine_in_fam_order(self):
        self.fam.write_text(self.fam.read_text() + "f S51\n")
        self.table.write_text(self.table.read_text().replace("\t3\t4\n", "\t-9\t4\n")
                              + "S51\tNA\tNA\t7\n")
        audit = self.stage02()
        self.assertEqual(audit["phenotype_qc_by_trait"]["B"]["n_valid"], 50)
        values = (self.out / "traits_by_name/gemma.B.txt").read_text().splitlines()
        self.assertEqual(values, ["1.0", "-9.0", *[f"{i}.0" for i in range(3, 51)], "NA"])

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_mlm_and_farmcpu_use_exact_stage02_values_and_ids(self):
        self.table.write_text("Taxa\tNear\tSigned\n0001\t1\t-9\nB\t1.000000000000001\tNA\nC\t1\t3\n")
        script = R_SCRIPT.parents[1] / "rmvp_traits.R"
        check = '''a <- commandArgs(TRUE)
source(a[1])
x <- read_rmvp_traits(a[2], c("Near", "Signed"), c("C", "B", "0001"))
stopifnot(identical(x$Taxa, c("C","B","0001")), identical(x$Signed, c(3,NA,-9)),
          identical(x$Near, c(1,1.000000000000001,1)), sd(x$Near) > 0)
for (ids in list(c("C","B"), c("C","B","B"), c("C","B","NA"))) {
  stopifnot(inherits(try(read_rmvp_traits(a[2], "Near", ids), silent=TRUE), "try-error"))
}
'''
        subprocess.run(["Rscript", "-e", check, script, self.table], check=True)

    def test_extra_samples_reported_by_trait(self):
        self.table.write_text(self.table.read_text() + "S51\tNA\t-9\t2\n")
        info = self.stage02()
        self.assertEqual((info["input_rows"], info["n_samples"], info["excluded_rows"]), (51, 50, 1))
        self.assertEqual(info["phenotype_qc_by_trait"]["B"]["excluded_observed"], 1)
        self.assertEqual(info["phenotype_qc_by_trait"]["A_BLUP"]["excluded_observed"], 0)

    def test_low_post_qc_coverage(self):
        self.fam.write_text("".join(f"f S{i}\n" for i in range(1,50)))
        with self.assertRaisesRegex(SystemExit, "A_BLUP.*49.*MAGMA.*50"):
            self.stage02()
        self.assertFalse(self.out.exists())

    def test_duplicate_and_invalid_phenotypes(self):
        self.fam.write_text("f S2\nf S1\n")
        self.herit.write_text("output_col,H2\nB,0.5\n")
        for text in ("Taxa\tB\nS1\t5\nS2\t7\nS1\t999\n", "Taxa\tB\tB\nS1\t1\t2\n",
                     "Taxa\tB\nS1\t1\n", "Taxa\tB\nS1\t2\nS2\t2\n",
                     "Taxa\tB\nS1\tNA\nS2\tNA\n", "Taxa\tB\nS1\tbad\nS2\t2\n"):
            self.table.write_text(text)
            with self.subTest(text=text), self.assertRaises(SystemExit):
                self.stage02("B")
        self.assertFalse((self.out / "traits.clean.tsv").exists())

    def test_invalid_or_unavailable_heritability(self):
        for value in ("-0.2", "1.12", "bad", "inf", "0.8\nA_BLUP,0.4"):
            self.herit.write_text(f"output_col,H2\nA_BLUP,{value}\n")
            with self.subTest(value=value), self.assertRaises(SystemExit):
                self.stage02()
        self.herit.write_text("output_col,H2\nA_BLUP,NA\n")
        audit = self.stage02()
        self.assertIsNone(audit["heritability_by_trait"]["A_BLUP"])
        self.assertEqual(audit["phenotype_qc_by_trait"]["A_BLUP"]["H2_status"], "MISSING_BLUP_H2")

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_reserved_blup_output_cannot_replace_sample_ids(self):
        if subprocess.run(["Rscript", "-e", 'quit(status=!requireNamespace("lme4", quietly=TRUE))']).returncode:
            self.skipTest("lme4 unavailable")
        rules = self.root / "rules.csv"
        meta = self.root / "meta.tsv"
        meta.write_text("Taxa\t亚种\n" + "".join(f"S{i}\tG{i%2}\n" for i in range(1, 51)))
        summary = self.root / "summary.csv"
        summary.write_text("trait,prefix,missing_rate_clean,n_uniq,R2_subpop\nEnv,Env,0,21,0\n")
        for output in ("Taxa", "if", "NA_real_"):
            rules.write_text("family_id,output_col,included_traits,scale_mode,near_duplicate_warning\n"
                             f"A,{output},A_BLUP;B,raw,FALSE\n")
            dest = self.root / ("output_" + output)
            run = subprocess.run(["Rscript", R_SCRIPT, self.table, rules, meta, summary, dest],
                                 capture_output=True, text=True)
            with self.subTest(output=output):
                self.assertNotEqual(run.returncode, 0)
                self.assertIn("Invalid trait name", run.stderr)
                self.assertFalse(dest.exists())

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_environment_overlap_and_fit_gate(self):
        if subprocess.run(["Rscript", "-e", 'quit(status=!requireNamespace("lme4", quietly=TRUE))']).returncode:
            self.skipTest("lme4 unavailable")
        base = self.root / "output"
        mb = base / "multienv_blup"
        mb.mkdir(parents=True)
        se = base / "single_env"
        se.mkdir()
        rng = np.random.default_rng(666)
        n = 620
        x = rng.normal(size=n)
        err = rng.normal(size=n) * 0.1
        err -= err.mean()
        left, right = x.copy(), x + 2
        left[310:] = np.nan
        right[:307] = np.nan
        right[308] += 0.07
        right[309] -= 0.06
        # A has only three joint observations. C has a singular environment fit.
        # Independent environment errors keep the positive control away from the
        # near-perfect correlation that can trigger lme4 convergence warnings.
        cols = {"A_1": left, "A_2": right, "B_1": x + rng.normal(0, .35, n),
                "B_2": x + rng.normal(0, .35, n) + 2,
                "C_1": x + err, "C_2": x - err, "D_1": x, "E_1": x}
        with (se / "traits.tsv").open("w") as fh:
            fh.write("Taxa\t" + "\t".join(cols) + "\n")
            for i in range(n):
                vals = ["NA" if np.isnan(a[i]) else str(a[i]) for a in cols.values()]
                fh.write(f"S{i}\t" + "\t".join(vals) + "\n")
        (base / "metadata.tsv").write_text("Taxa\t亚种\n" + "".join(f"S{i}\tG{i%2}\n" for i in range(n)))
        (base / "summary.csv").write_text(
            "trait,prefix,missing_rate_clean,n_uniq,R2_subpop\nE_1,E,0,620,0.07\n")
        (mb / "trait_family_rules.csv").write_text(
            "family_id,output_col,included_traits,scale_mode,near_duplicate_warning\n"
            "A,A_BLUP,A_1;A_2,raw,FALSE\n"
            "B,Height,B_1;B_2,raw,FALSE\nC,C_BLUP,C_1;C_2,raw,FALSE\nD,D_BLUP,D_1,zscore,FALSE\n")
        run = subprocess.run(["Rscript", str(R_SCRIPT), str(se / "traits.tsv"),
                              str(mb / "trait_family_rules.csv"), str(base / "metadata.tsv"),
                              str(base / "summary.csv"), str(self.root / "predictions"), "30", "0.5"],
                             cwd=self.root, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        self.assertEqual(run.returncode, 0, run.stdout)
        base = self.root / "predictions"
        concurrent = self.root / "parallel"
        params = list(run.args)
        params[6] = str(concurrent)
        subprocess.run([*params, "2"], cwd=self.root, capture_output=True, check=True, timeout=90)
        for f in base.rglob("*"):
            if f.is_file():
                self.assertEqual(f.read_bytes(), (concurrent / f.relative_to(base)).read_bytes(), f.name)
        mb = base / "multienv_blup"
        self.herit = mb / "trait_family_heritability.csv"
        a, b, c, d = read(self.herit)
        self.assertEqual((b["source_type"], d["source_type"]), ("BLUP", "zBLUP"))
        self.assertEqual((a["n_taxa_repeated"], a["recommend_level"]), ("3", "Review_Overlap"))
        self.assertEqual(b["recommend_level"], "Core_HighStability", run.stdout)
        self.assertEqual((c["singular_fit"], c["recommend_level"]), ("TRUE", "Review_Fit"))
        self.assertEqual(d["fit_converged"], "FALSE")
        self.assertEqual(read(mb / "trait_environment_overlap.csv")[0]["n_joint"], "3")
        self.table = base / "gwas_ready/phenotypes_recommended.tsv"
        self.assertEqual(set(read(self.table, "\t")[0]), {"Taxa", "Height", "E_1"})
        audit = self.stage02("Height,E_1")
        self.assertEqual(audit["phenotype_qc_by_trait"]["Height"]["H2_status"], "EXTERNAL_QC_REPORTED")


if __name__ == "__main__":
    unittest.main()
