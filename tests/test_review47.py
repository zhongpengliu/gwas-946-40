"""Additional diagnostic outputs do not select loci, impute measurements or refit the GWAS."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np


class DepthReview(unittest.TestCase):
    def test_sample_call_rates_are_keyed_by_id_with_unrounded_counts(self):
        from workflow.scripts.stage11.missingness import sample_rates

        with TemporaryDirectory() as tmp:
            f = Path(tmp) / "rates.imiss"
            f.write_text(
                "FID IID MISS_PHENO N_MISS N_GENO F_MISS\nf 002 N 501 10000 0.05\nf 001 N 5 100 0.05\n"
            )
            self.assertEqual(sample_rates(f, ["001", "002"]), {"001": 0.95, "002": 0.9499})
            with self.assertRaises(ValueError):
                sample_rates(f, ["001", "bad"])
            f.write_text(f.read_text() + "f 001 N 0 10 0\n")
            with self.assertRaises(ValueError):
                sample_rates(f, ["001", "002"])

    def test_depth_is_per_sample_including_zero_and_missing_genotypes(self):
        from workflow.scripts.vcf_depth import depth_means

        def lines():
            yield "1\tB=.\tA=0\n"
            yield "2\tB=9\tA=6\n"
            yield "3\tB=.\tA=.\n"

        self.assertEqual(depth_means(lines(), ["A", "B"]), {"A": (2, 3.0), "B": (1, 9.0)})
        self.assertEqual(depth_means([], ["A"]), {"A": (0, None)})
        for row in ("1\tB=1\tB=1", "2\tA=1", "3\tA=3\tC=0", "2\tA=1\tB=-1"):
            with self.assertRaises(ValueError):
                depth_means([row], ["A", "B"])

    def test_trigger_and_fixed_group_comparison_under_depth_filter(self):
        from workflow.scripts.stage11.missingness import review_reason, review_gene
        from workflow.scripts.stage11.validate_gene_haplotypes import test_contrast

        self.assertEqual(review_reason(5, 50, 0.05), "NONE")
        self.assertEqual(review_reason(6, 50, float("nan")), "UNTYPED_FRACTION")
        self.assertEqual(review_reason(1, 50, 0.01), "UNTYPED_ASSOCIATION")
        ids = [f"A{i}" for i in range(50)]
        labels = dict(
            zip(
                ids,
                ["Hap_A"] * 21 + ["Hap_B"] * 15 + ["Hap_C"] * 6 + ["Untyped"] * 7 + ["Heterozygous"],
                strict=True,
            )
        )
        phe = {s: (i % 4) + (i >= 21) * 5 for i, s in enumerate(ids)}
        pop = {s: ("X" if i % 2 else "Y") for i, s in enumerate(ids)}
        rates = {s: (0.94 if i == 0 else 0.95) for i, s in enumerate(ids)}
        good = {s: (3, 6.0) for s in ids}
        right = {s: (3, 6.0) if i < 36 else (0, None) for i, s in enumerate(ids)}
        target = dict(QTL_ID="q", Gene_ID="g")
        rec = dict(
            N_Untyped_Pheno=7,
            Untyped_Sensitivity_QK_P=0.04,
            Untyped_Test_Status="OK",
            Extraction_Region="GeneBody",
            Hap_List="Hap_A,Hap_B,Hap_C",
            N_Typed_Pheno=42,
            Depth_Status="OK",
        )
        args = (target, rec, ids, phe, labels, pop, rates, np.zeros((50, 1)), np.eye(50), 5, test_contrast)
        summary, samples = review_gene(*args, depths=(good, good, right))
        self.assertEqual(len(samples), 50)
        self.assertEqual([r["Subset"] for r in summary], ["ALL", "HIGH_DEPTH", "SUBPOP", "SUBPOP"])
        full, filt, x, y = summary
        self.assertEqual(
            (full["N_Pheno"], full["N_Untyped"], full["N_Partial"], full["N_Het"]), (50, 7, 0, 1)
        )
        self.assertEqual((filt["N_QK"], filt["N_Reference"], filt["Groups"]), (35, 36, "Hap_A,Hap_B"))
        self.assertEqual((filt["Pair_A"], filt["Pair_B"]), ("Hap_A", "Hap_B"))
        self.assertEqual(filt["Status"], "OK")
        self.assertLess(filt["Delta_B_minus_A"], 6)
        self.assertGreater(filt["CI95_Low"], 0)
        self.assertEqual(x["Groups"], "Hap_A,Hap_B")
        self.assertEqual(samples[-1]["High_Depth"], "NA")
        self.assertEqual(samples[-1]["Right_DP"], "NA")
        self.assertEqual(summary[0]["Trigger"], "UNTYPED_FRACTION,UNTYPED_ASSOCIATION")
        self.assertEqual(review_gene(*args, depths=None)[0][1]["Status"], "NO_FLANK_DEPTH")
        # Missing GTs can still trigger review when FORMAT/DP is absent for all called sites.
        labels.update({s: "Depth_Missing" for s in ids if labels[s] != "Untyped"})
        rec.update(Hap_List="None", N_Typed_Pheno=0, Depth_Status="FORMAT_DP_ABSENT", Untyped_Test_Status="FORMAT_DP_ABSENT",
                   Untyped_Sensitivity_QK_P=float("nan"))
        rows, _ = review_gene(*args, depths=None)
        self.assertEqual({r["Status"] for r in rows}, {"FORMAT_DP_ABSENT"})
        self.assertEqual({r["QK_P"] for r in rows}, {"NA"})


class ScaleReview(unittest.TestCase):
    def test_probe_keeps_transformation_and_decision(self):
        import shutil
        import subprocess

        if not shutil.which("Rscript"):
            self.skipTest("Rscript required")
        script = Path(__file__).resolve().parents[1] / "workflow/scripts/stage05/fast3_scale.R"
        code = r"""
        source(commandArgs(TRUE)[1])
        raw <- c(.01, .01, -.02, -.01, .03)
        y <- qnorm((rank(raw)-0.5)/5)
        fit <- list(y=y-mean(y),X=matrix(1,5,1),W=rep(1,5))
        observed <- list()
        # A deterministic solver boundary for checking the diagnostic interface.
        solve_pair <- function(model,k) {
          observed[[length(observed)+1]] <<- list(model$y,k,runif(1))
          g <- if(sd(model$y)>1.1) 75 else 0
          data.frame(Round=1,E=25,G=g,Status=if(g==0)"NONPOSITIVE_G" else "CONVERGED")
        }
        before <- fit
        d <- paired_scale(fit,raw,diag(5),2026,"HE_NATIVE",solve_pair)
        stopifnot(d$Transform=="RANK_INT",d$Decision=="HE_NATIVE",d$Status=="SCALE_SENSITIVE",
                  d$Original_Status=="NONPOSITIVE_G",d$SD10_Status=="CONVERGED",d$SD10_Fraction==.75,
                  is.na(d$Original_Fraction),is.na(d$Fraction_Delta),identical(before,fit),
                  identical(observed[[1]][2:3],observed[[2]][2:3]),
                  abs(cor(observed[[1]][[1]],observed[[2]][[1]])-1)<1e-12,
                  abs(sd(observed[[2]][[1]])-10)<1e-12)
        stopifnot(identical(d$SD1_Status,"NONPOSITIVE_G"),identical(d$Path_Change,"YES"))
        fit$y <- c(-2,-1,0,1,2)
        d <- paired_scale(fit,fit$y,diag(5),2026,"AI_CHECKED",solve_pair)
        stopifnot(d$Transform=="CENTERED",d$Status=="BOTH_CONVERGED",d$Fraction_Delta==0, identical(d$SD1_Status,"NONPOSITIVE_G"), identical(d$Path_Change,"YES"))
        d <- paired_scale(fit,fit$y,diag(5),2026,"HE_AFTER_AI",
                         function(model,k) data.frame(Round=1,G=0,E=1,Status="NONPOSITIVE_G"))
        stopifnot(d$Status=="BOTH_UNRESOLVED", is.na(d$SD10_Fraction),identical(d$Path_Change,"NO"))
        stopifnot(inherits(try(paired_scale(fit,rev(fit$y),diag(5),2026,"AI_CHECKED",solve_pair),silent=TRUE),"try-error"))
        """
        subprocess.run(["Rscript", "--vanilla", "-e", code, str(script)], check=True)


class SupplementalLD(unittest.TestCase):
    def test_anchors_respect_chromosomes_missingness_and_population_labels(self):
        from workflow.scripts.stage08.interchr import compare

        panel = {
            "a": bytes([0, 0, 3, 3, 1, 3]),
            "b": bytes([3, 3, 0, 0, 3, 1]),
            "c": bytes([0, 3, 0, 3, 1, 3]),
            "mono": bytes([0] * 6),
        }
        q = dict(
            QTL_ID="q",
            Rep_SNP="a",
            CHR="1",
            Evidence_Tier="Tier 1",
            Max_InterChr_Anchor="None",
            InterChr_LD_Status="LD_NOT_TESTED",
        )
        before = q.copy()
        pools = {"BONF": {"a": 1}, "P_EFF": {"c": 1, "b": 2, "mono": 3}, "BACKGROUND": {"c": 4}}
        row, sub = compare(q, pools, panel, [0, 1, 2, 3, 4], ["P", "P", "Q", "Q", "Q", "Q"], 0.25)
        self.assertEqual(row["Reference"], "P_EFF")
        self.assertEqual(row["Anchor"], "b")
        self.assertEqual((row["N_Anchors"], row["N_Estimable"]), (2, 1))
        self.assertEqual((row["Panel_N"], row["Panel_r2"], row["Pheno_N"], row["Pheno_r2"]), (4, 1.0, 4, 1.0))
        self.assertEqual(row["Supplement_Status"], "HIGH_LD")
        self.assertEqual([r["Subpop"] for r in sub], ["P", "Q"])
        self.assertEqual([r["Pheno_r2"] for r in sub], ["NA", "NA"])
        self.assertEqual(q, before)
        pools["P_EFF"].pop("b")
        row, sub = compare(q, pools, panel, [0, 1, 2, 3], ["P"] * 6, 0.25)
        self.assertEqual((row["Reference"], row["Anchor"]), ("BACKGROUND", "c"))
        self.assertEqual(row["Pheno_r2"], 0.0)
        self.assertTrue(row["Peff_Attempted"] and not row["Peff_Estimable"])
        pools["BACKGROUND"] = {}
        row, sub = compare(q, pools, panel, [0, 1, 2, 3], ["P"] * 6, 0.25)
        self.assertEqual(row["Supplement_Status"], "UNESTIMABLE")
        self.assertEqual(sub, [])
        pools["P_EFF"] = {}
        row, sub = compare(q, pools, panel, [0, 1, 2, 3], ["P"] * 6, 0.25)
        self.assertEqual(row["Supplement_Status"], "NO_REFERENCE")

    def test_a_formal_ld_pair_cannot_silently_fall_back_to_background(self):
        from workflow.scripts.stage08.interchr import compare

        q = dict(QTL_ID="q", Rep_SNP="a", CHR="1", Evidence_Tier="Tier 3",
                 Max_InterChr_Anchor="b", InterChr_LD_Status="WARN_InterChrLD")
        pools = {"BONF": {"a": 1}, "P_EFF": {}, "BACKGROUND": {"x": 2}}
        panel = {"a": bytes([0, 0, 3, 3]), "x": bytes([3, 0, 3, 0])}
        with self.assertRaisesRegex(ValueError, "anchor"):
            compare(q, pools, panel, range(4), ["P"] * 4, 0.25)

    def test_top_one_is_primary_model_and_ties_are_deterministic(self):
        from workflow.scripts.stage08.interchr import top_markers

        with TemporaryDirectory() as tmp:
            f = Path(tmp) / "std"
            f.write_text(
                "SNP\tCHR\tBP\tP\tMODEL\nc\t1\t50\t0.008\tm\nb\t1\t20\t0.008\tm\n"
                "a\t1\t5\t0.07\tm\ns\t2\t1\t0.046\tm\n"
            )
            self.assertEqual(top_markers(f, "m"), {"b": (1, 20, 0.008), "s": (2, 1, 0.046)})
            with self.assertRaises(ValueError):
                top_markers(f, "another")


class ModelSensitivity(unittest.TestCase):
    def test_rebuilt_overlap_is_not_fixed_representative_or_new_evidence(self):
        from workflow.scripts.stage14.model_sensitivity import reassess

        row = dict(
            Trait="Y",
            QTL_ID="q",
            Rep_SNP="x",
            QC_Flag="PASS",
            Evidence_Tier="Tier 1",
            Regional_Tier="Tier 1",
            Tier1_Min_Lead_r2="0.6",
            CampA_Models="gemma_lmm",
            CampA_Bonf_Models="gemma_lmm",
            CampA_Peff_Models="gemma_lmm",
            CampB_Models="fast3_qtn",
            Model_Lead_r2="gemma_lmm:1; fast3_qtn:0.74",
        )
        matches = [
            dict(Without_QTL_ID="q2", Without_Rep_SNP="y", Without_Evidence_Tier="Tier 1", Change="SPLIT"),
            dict(Without_QTL_ID="q3", Without_Rep_SNP="z", Without_Evidence_Tier="Tier 3", Change="SPLIT"),
        ]
        report = reassess(row, matches, "ELIGIBLE", 2)
        self.assertEqual(report["Strict_Tier"], "Tier 2")
        self.assertEqual(report["Fixed_Without_Fast3"], "Tier 2")
        self.assertEqual(report["Rebuilt_Overlap_Tiers"], "Tier 1;Tier 3")
        self.assertEqual(report["Rebuilt_Same_Rep_Tier"], "NA")
        self.assertEqual(report["Worst_Single_Omission"], "Tier 3")
        self.assertIn("gemma_lmm=Tier 3", report["Omission_Tiers"])
        self.assertEqual(row["Evidence_Tier"], "Tier 1")
        with self.assertRaises(ValueError):
            reassess(row, matches, "DIAGNOSTIC_ONLY", 0)
        row.update(
            CampB_Models="None", Regional_Tier="Tier 2", Evidence_Tier="Tier 2", Model_Lead_r2="gemma_lmm:1"
        )
        for status in ("DIAGNOSTIC_ONLY", "DISABLED", "ELIGIBLE"):
            report = reassess(row, [] if status != "ELIGIBLE" else matches, status, 0)
            self.assertEqual(report["Rebuilt_Overlap_Tiers"], "NA")
            self.assertEqual(report["Strict_Tier"], "Tier 2")
            self.assertEqual(report["Fixed_Without_Fast3"], "NA")
        row["Evidence_Tier"] = "Tier 1"
        with self.assertRaises(ValueError):
            reassess(row, matches, "ELIGIBLE", 1)


class DeliveryDiagnostics(unittest.TestCase):
    def test_group_depth_distinguishes_unmeasured_from_zero(self):
        from workflow.scripts.stage15.reviews import depth_summary

        a = dict(
            QTL_ID="q",
            Gene_ID="g",
            Taxa="s1",
            Hap_Group="Untyped",
            Call_Rate="0.9",
            High_Depth="NO",
            Gene_DP="0",
            Left_DP="4",
            Right_DP="7",
        )
        rows = [
            a,
            dict(a, Taxa="s2", Gene_DP="NA", Left_DP="NA", High_Depth="NA"),
            dict(a, Taxa="s3", Hap_Group="Hap_00", Gene_DP="10"),
        ]
        result = {r["Group"]: r for r in depth_summary("T", rows)}
        self.assertEqual(set(result), {"COMMON_HOMOZYGOTES", "Untyped"})
        r = result["Untyped"]
        self.assertEqual((r["N"], r["N_Gene_DP"], r["Median_Gene_DP"], r["N_Gene_Zero"]), (2, 1, 0, 1))
        self.assertEqual(r["N_Flanks_Unobserved"], 1)
        self.assertEqual(result["COMMON_HOMOZYGOTES"]["N_Gene_Zero"], 0)
        with self.assertRaises(ValueError):
            list(depth_summary("T", rows + [a]))

    def test_all_three_scale_paths_and_stage05_admission_agree(self):
        from workflow.scripts.stage15.reviews import scale_info

        record = dict(
            Trait="Y",
            Decision="HE_NATIVE",
            Status="SCALE_SENSITIVE",
            Path_Change="YES",
            Original_Status="NONPOSITIVE_G",
            SD10_Status="CONVERGED",
            SD1_Status="NONPOSITIVE_G",
            Original_Fraction="NA",
            SD1_Fraction="NA",
            SD10_Fraction="0.56",
            Target_SD="10",
            Fraction_Delta="NA",
            N="50",
            Seed="36",
            Transform="CENTERED",
        )
        summary = dict(Fast3_Null="HE_NATIVE", Fast3_Evidence="DIAGNOSTIC_ONLY", Fast3_Calibration="full")
        self.assertEqual(scale_info(record, summary, 50, 36)["Fast3_Scale_Change"], "YES")
        for bad in (
            {"Decision": "AI_CHECKED"},
            {"N": "60"},
            {"Path_Change": "NO"},
            {"Seed": "999"},
            {"Original_Fraction": "0.0"},
            {"SD10_Fraction": "inf"},
        ):
            with self.assertRaises(ValueError):
                scale_info(dict(record, **bad), summary, 50, 36)
        self.assertEqual(
            scale_info(None, dict(Fast3_Calibration="DISABLED"), 50, 36)["Fast3_Scale_Change"], "NA"
        )

    def test_table_s2_s3_new_columns_and_diagnostic_tabs_do_not_change_genes(self):
        from workflow.models import VERSION
        from workflow.scripts.stage15.report import supplement
        from types import SimpleNamespace
        from openpyxl import load_workbook

        key = dict(Trait="X", QTL_ID="q")
        sensitivity = dict(
            key,
            Strict_Tier="Tier 2",
            Lower_If_Omitted="a",
            Worst_Single_Omission="Tier 2",
            Fixed_Without_Fast3="Tier 2",
            Rebuilt_Status="SPLIT",
            Rebuilt_Overlap_Tiers="Tier 1;Tier 3",
            Rebuilt_Same_Rep_Tier="NA",
        )
        reviews = dict(
            Model_Sensitivity=[sensitivity],
            InterChr_LD=[dict(key, Reference="BACKGROUND", Supplement_Status="HIGH_LD")],
            InterChr_Subgroups=[],
            Haplotype_Sensitivity=[
                dict(
                    key,
                    Gene_ID="g",
                    Subset="ALL",
                    Trigger="UNTYPED_FRACTION",
                    N_Untyped=11,
                    Full_Untyped_P="0.1",
                )
            ],
            Depth_Summary=[],
            Fast3_Scale=[],
            Trait_Pairs=[],
        )
        batch = SimpleNamespace(
            coverage=[],
            master=[],
            master_fields=["Trait"],
            reviews=reviews,
            cfg=dict(pipeline_version=VERSION, models=dict(conditional_lmm=False)),
        )
        candidates = [dict(key, Gene_ID="g", Priority_Class="Catalog_Hit", BH_Planned="0.2")]
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            supplement(
                batch,
                SimpleNamespace(traits=["X"]),
                [{"Trait": "X"}],
                [dict(key, MSUID="other")],
                candidates,
                [],
                (["Trait"], []),
                (["Trait"], []),
                folder,
                [],
            )
            book = load_workbook(folder / "Supplementary_Tables_S1_to_S6.xlsx", read_only=True)
            try:
                results = []
                for title in ("Table_S2_Known_Genes", "Table_S3_Candidates"):
                    fields, record = list(book[title].values)
                    self.assertEqual(len(fields), len(set(fields)))
                    results.append(dict(zip(fields, record, strict=True)))
                self.assertEqual(results[0]["Missingness_Trigger"], "NA")
                self.assertEqual(results[1]["Missingness_Trigger"], "UNTYPED_FRACTION")
                self.assertEqual(results[1]["BH_Planned"], 0.2)
                self.assertEqual(results[0]["Rebuilt_Overlap_Tiers"], "Tier 1;Tier 3")
            finally:
                book.close()
            self.assertTrue((folder / "Diagnostics/Model_Sensitivity.tsv").exists())
            self.assertNotIn("Missingness_Trigger", candidates[0])


class MethodText(unittest.TestCase):
    def test_solver_calibration_and_family_follow_actual_settings(self):
        import yaml
        from types import SimpleNamespace
        from workflow.scripts.stage15.methods import analysis_details

        cfg = yaml.safe_load((Path(__file__).parents[1] / "config/config.yaml").read_text())
        cfg.update(pipeline_version="4.7.0")
        cfg["models"].update(fast3_qtn=True)
        cfg["models"].pop("mlmm")
        batch = SimpleNamespace(
            cfg=cfg,
            mode="matched",
            identity={"study_wide_n_traits": 7},
            qc={"sugg_p": 0.00001, "bonf_p": 0.0000005, "p_eff": 1.5e-6, "panel30k_snps": 15326},
            coverage=[dict(Correction_Scope="PARTIAL", M_Batch=17, M_Planned="NA", N_Estimable=11)],
        )
        rows = [dict(Fast3_Evidence="ELIGIBLE", Fast3_Scale_Change="YES", SuSiE_Windows=4, SuSiE_Converged=3)]
        cn, en = analysis_details(batch, rows)
        for text in (cn, en):
            for token in (
                "Cholesky",
                "QR",
                "Fast3",
                "16,384",
                "BH_Planned",
                "1e-07",
                "2e-05",
                "300",
                "15,326",
                "3/4",
                "SD=1",
                "SD=10",
                "Q+K",
                "Wald F",
                "17",
                "11",
                "Kansas",
            ):
                self.assertIn(token, text)
        self.assertIn("一维", cn)
        self.assertIn("unavailable", en)
        cfg["finemapping"].update(input_mode="wald", solver="original", method="moments", coverage=0.90)
        cfg["models"].update(fast3_qtn=False, blink=False, blupmrllm=False, remmax=False, rmvp_farmcpu=False)
        del cfg["fast3"], cfg["blupmrllm"], cfg["remmax"]
        batch.mode = "wald"
        batch.coverage[0].update(Correction_Scope="COMPLETE", M_Planned=29)
        rows[0].update(Fast3_Evidence="DISABLED", Fast3_Scale_Change="NA")
        for text in analysis_details(batch, rows):
            for token in ("1e-07", "Cholesky", "16,384", "SD=10", "Kansas", "REMMAX", "FarmCPU"):
                self.assertNotIn(token, text)
            for token in ("Wald", "moments", "0.9", "1e-3", "29"):
                self.assertIn(token, text)


class PortableSite(unittest.TestCase):
    def test_relative_deployment_resources_resolve_from_site_file(self):
        from workflow.site import load_site
        from argparse import Namespace
        import yaml

        template = yaml.safe_load((Path(__file__).parents[1] / "config/config.yaml").read_text())
        with TemporaryDirectory() as tmp:
            site = Path(tmp) / "station.yaml"
            cfg = dict(
                site_only=True,
                prefix="panel_X",
                panel_dir="data/panel",
                input={k: "data/" + k for k in template["input"]},
                runtime={k: "tools/" + k for k in template["runtime"]},
            )
            cfg["runtime"].update(
                container_engine="apptainer",
                plot_python="plots/bin/python",
                singularity_bind="./mount",
                fast3_conda_env="abc",
                ricepilaf_conda_env="./conda/ricepilaf",
            )
            site.write_text(yaml.safe_dump(cfg))
            args = Namespace(site=site, panel=None, bpea=False)
            effective = load_site(args)
            self.assertEqual(effective["runtime"]["container_engine"], "apptainer")
            self.assertEqual(effective["runtime"]["fast3_conda_env"], "abc")
            self.assertEqual(effective["runtime"]["plot_python"], str(site.parent / "plots/bin/python"))
            self.assertEqual(
                effective["runtime"]["ricepilaf_conda_env"], str(site.parent / "conda/ricepilaf")
            )
            self.assertEqual(effective["panel_dir"], str((site.parent / "data/panel").resolve()))
            self.assertEqual(effective["input"]["ref_gff3"], str(site.parent / "data/ref_gff3"))
            self.assertNotIn("comput3", str(effective))
            self.assertNotIn("population_snp", str(effective))
            self.assertEqual(
                effective["consensus"],
                load_site(
                    Namespace(site=Path(__file__).parents[1] / "config/config.yaml", panel=None, bpea=False)
                )["consensus"],
            )
            for bad in (
                dict(cfg, fast3={"svmlod": 1}),
                dict(cfg, runtime={**cfg["runtime"], "container_engine": "other"}),
            ):
                site.write_text(yaml.safe_dump(bad))
                with self.assertRaises(ValueError):
                    load_site(args)

    def test_site_file_resolves_virtualenv_without_dereferencing_interpreter(self):
        import yaml
        from workflow.site import load_site
        from argparse import Namespace
        from gwas import ROOT
        import sys

        with TemporaryDirectory() as tmp:
            site = Path(tmp) / "site.yaml"
            portable = site.parent / "venv/bin/python3"
            portable.parent.mkdir(parents=True)
            portable.symlink_to(sys.executable)
            cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
            cfg["runtime"]["plot_python"] = "venv/bin/python3"
            site.write_text(yaml.safe_dump(cfg))
            self.assertEqual(
                load_site(Namespace(site=site, bpea=False, panel=None))["runtime"]["plot_python"],
                str(portable),
            )
