"""Contracts for GAPIT on phenotype-independent LD-pruned panels."""

import unittest
from pathlib import Path

import yaml

from workflow.models import MULTI_LOCUS, validate_models
from workflow.site import active_runtime

ROOT = Path(__file__).resolve().parents[1]


class ModelChoice(unittest.TestCase):
    def test_hd_pair_defaults_and_independent_switches(self):
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        validate_models(cfg)
        models = cfg["models"]
        self.assertEqual(
            {m for m in MULTI_LOCUS if models[m]}, {"rmvp_farmcpu", "blupmrllm", "blink", "mlmm"}
        )
        models["blink"] = False
        self.assertIn("blink_rscript", active_runtime(models))
        models["mlmm"] = False
        self.assertNotIn("r_libs_dir", active_runtime(models))
        models["mlmm"] = True
        cfg["qc"]["panel_hd_ld_r2"] = 1.1
        with self.assertRaisesRegex(ValueError, "panel_hd"):
            validate_models(cfg)

    def test_read_only_47_preserves_configuration(self):
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg["pipeline_version"] = "4.7.0"
        cfg["models"].pop("mlmm", None)
        validate_models(cfg)
        self.assertNotIn("mlmm", cfg["models"])


class GenotypePanel(unittest.TestCase):
    def test_validate_retained_dosage_and_sample_order(self):
        from tempfile import TemporaryDirectory
        from workflow.scripts.stage01.hd_panel import check_subset

        with TemporaryDirectory() as tmp:
            full, hd = Path(tmp) / "all", Path(tmp) / "pruned"
            for stem in (full, hd):
                stem.with_suffix(".fam").write_text("A A 0 0 0 -9\nB B 0 0 0 -9\n")
            kept = "1 b 0 12 T A\n"
            full.with_suffix(".bim").write_text("1 a 0 2 A C\n" + kept)
            full.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 3, 12]))
            hd.with_suffix(".bim").write_text(kept)
            hd.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 12]))
            qc = {"n_samples": 2, "n_snps_M": 2}
            self.assertEqual(check_subset(full, hd, qc), 1)
            hd.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 3]))
            with self.assertRaisesRegex(ValueError, "BED"):
                check_subset(full, hd, qc)
            hd.with_suffix(".fam").write_text("B B 0 0 0 -9\nA A 0 0 0 -9\n")
            with self.assertRaisesRegex(ValueError, "FAM"):
                check_subset(full, hd, qc)

    def test_batch_qc_does_not_write_into_reference(self):
        from workflow.models import scan_qc_path

        cfg = dict(panel_dir="/ref", output_dir="/results", models=dict(blink=False, mlmm=True))
        self.assertEqual(str(scan_qc_path(cfg)), "/results/Stage05_GAPIT_Panel/qc_metrics.json")
        cfg["pipeline_version"] = "4.7.0"
        self.assertEqual(str(scan_qc_path(cfg)), "/ref/Stage01_GenotypeQC/qc_metrics.json")
        del cfg["panel_dir"]
        self.assertEqual(str(scan_qc_path(cfg)), "/results/Stage01_GenotypeQC/qc_metrics.json")


class ScanOutput(unittest.TestCase):
    def test_hd_threshold_in_consensus(self):
        from workflow.scripts.stage08.trait_hit_qc import signal_status

        qc = dict(bonf_alpha=0.05, panel30k_snps=2, panel_hd_snps=10, sugg_p=0.0001)
        for model in ("blink", "mlmm"):
            hit = dict(MODEL=model, P=0.004, INVALID_P=False, STAT=None)
            self.assertEqual(signal_status(hit, {}, qc), "PASS")
            hit["P"] = 0.005
            self.assertEqual(signal_status(hit, {}, qc), "P_ABOVE_THRESHOLD")

    def test_mlmm_formal_hits_and_no_selected_markers(self):
        import csv
        import json
        import subprocess
        import sys
        from tempfile import TemporaryDirectory

        script = ROOT / "workflow/scripts/stage05/standardize_mlmm.py"
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "panel.bim").write_text("1 a 0 100 A T\n1 b 0 200 C G\n")
            (work / "qc.json").write_text('{"panel_hd_snps":2,"panel30k_snps":1,"bonf_alpha":0.05}')
            (work / "mlmm.tsv").write_text("SNP\tpval\teffect\nb\t0.001\t-1\na\t0.02\t2\n")
            (work / "steps.tsv").write_text(
                "step_\tncof\textBIC\th2\tcof\nfwd0\t0\t22\t0.4\t+NA\nfwd1\t1\t19\t0.3\t+a\nbwd0\t1\t19\t0.3\t-NA\nbwd1\t0\t22\t0.4\t-a\n"
            )
            (work / "selected.tsv").write_text("SNP\na\n")

            def run(ok=True):
                r = subprocess.run(
                    [
                        sys.executable,
                        script,
                        "--bim",
                        "panel.bim",
                        "--raw",
                        ".",
                        "--qc-json",
                        "qc.json",
                        "--trait",
                        "Blade",
                        "--out-audit",
                        "audit",
                        "--out-sig",
                        "sig",
                        "--out-manht",
                        "manht",
                    ],
                    cwd=work,
                    text=True,
                    capture_output=True,
                )
                self.assertEqual(r.returncode == 0, ok, r.stderr)
                if not ok:
                    return
                with (work / "sig").open() as f:
                    return list(csv.DictReader(f, delimiter="\t")), json.loads((work / "audit").read_text())

            sig, audit = run()
            self.assertEqual([(r["SNP"], r["A1"], float(r["BETA"])) for r in sig], [("a", "A", 2)])
            self.assertEqual((audit["n_sig"], audit["n_passing_p"], audit["best_step"]), (1, 2, "fwd1"))
            (work / "selected.tsv").write_text("SNP\nb\n")
            run(False)
            (work / "steps.tsv").write_text((work / "steps.tsv").read_text().replace("22", "12"))
            (work / "selected.tsv").write_text("SNP\n")
            sig, audit = run()
            self.assertEqual((sig, audit["n_selected"]), ([], 0))
            (work / "mlmm.tsv").write_text("SNP\tpval\teffect\na\t0.001\t2\n")
            run(False)
            (work / "invariant.tsv").write_text("SNP\tCHR\tBP\tN_Called\tN_Classes\nb\t1\t200\t50\t1\n")
            sig, audit = run()
            self.assertEqual((audit["n_panel"], audit["n_reported"], audit["invariant_snps"]), (2, 1, ["b"]))
            self.assertEqual(audit["bonf_hd"], 0.025)
            (work / "invariant.tsv").write_text("SNP\tCHR\tBP\tN_Called\tN_Classes\na\t1\t100\t50\t1\n")
            run(False)


class GapitInputs(unittest.TestCase):
    def test_missing_ids_aliases_and_unit_change(self):
        import shutil
        import subprocess

        if not shutil.which("Rscript"):
            self.skipTest("needs R")
        script = ROOT / "workflow/scripts/stage05/gapit_input.R"
        code = """
        source(commandArgs(TRUE)[1])
        ids <- c("a","b","c","d","e","f")
        pc <- matrix(c(0,1,0,1,2,2), ncol=1)
        y <- c(2,4,8,1,NA,3)
        raw <- cbind(a=c(0,0,2,0,1,NA), b=c(2,2,NA,2,0,2), c=c(NA,NA,NA,NA,1,NA))
        stats <- observed_classes(raw, !is.na(y))
        stopifnot(all(stats$N_Called == c(4,4,0)), all(stats$N_Classes == c(2,1,0)))
        check_design(y,pc)
        check_design(y*10/sd(y,na.rm=TRUE),pc)
        stopifnot(identical(align_rows(data.frame(Taxa=rev(ids),val=6:1),ids)$val,1:6))
        stopifnot(inherits(try(align_rows(data.frame(Taxa=ids[-1]),ids),silent=TRUE),"try-error"))
        stopifnot(inherits(try(align_rows(data.frame(Taxa=c(ids,"a")),ids),silent=TRUE),"try-error"))
        stopifnot(inherits(try(check_design(y,cbind(pc,pc)),silent=TRUE),"try-error"))
        stopifnot(inherits(try(check_design(1+2*pc[,1],pc),silent=TRUE),"try-error"))
        """
        subprocess.run(["Rscript", "--vanilla", "-e", code, str(script)], check=True)


class Review(unittest.TestCase):
    def test_stage14_omits_mlmm_while_holding_the_region_fixed(self):
        from workflow.scripts.stage14.model_sensitivity import reassess

        row = dict(
            Trait="Blade",
            QTL_ID="Q",
            Rep_SNP="a",
            QC_Flag="PASS",
            Regional_Tier="Tier 1",
            Evidence_Tier="Tier 1",
            Tier1_Min_Lead_r2="0.6",
            CampA_Models="gemma_lmm",
            CampA_Bonf_Models="gemma_lmm",
            CampA_Peff_Models="gemma_lmm",
            CampB_Models="mlmm",
            Model_Lead_r2="gemma_lmm:1;mlmm:0.9",
        )
        report = reassess(row, [], "DISABLED", 0)
        self.assertIn("mlmm=Tier 2", report["Omission_Tiers"])
        self.assertEqual(report["Rebuilt_Status"], "NOT_INFORMATIVE")

    def test_count_outputs_and_disabled_models(self):
        from workflow.gapit import summary

        row = summary(
            {
                "mlmm": dict(
                    n_selected=3,
                    n_passing_p=2,
                    n_sig=1,
                    best_step="bwd3",
                    max_forward=9,
                    optimum_at_limit=False,
                    n_panel=123456,
                    bonf_hd=1e-7,
                )
            }
        )
        self.assertEqual((row["HD_SNPs"], row["BLINK_N_Sig"], row["MLMM_N_Sig"]), (123456, "NA", 1))
        self.assertEqual(row["MLMM_Best_Step"], "bwd3")
        self.assertEqual(summary({})["MLMM_N_Sig"], "NA")

    def test_handoff_requires_exact_intersection_and_valid_forward_limit(self):
        from tempfile import TemporaryDirectory
        from workflow.gapit import check_audit
        import json

        qc = dict(panel_hd_snps=100, bonf_alpha=0.05)
        data = dict(
            model="mlmm",
            trait="Blade",
            n_panel=100,
            n_valid=100,
            n_reported=100,
            n_invariant=0,
            invariant_snps=[],
            bonf_hd=0.0005,
            selection="extBIC",
            selected=["a", "b"],
            n_selected=2,
            passing_p=["a", "c"],
            n_passing_p=2,
            sig_snps=["a"],
            n_sig=1,
            best_step="bwd7",
            max_forward=9,
            search_limit_reached=True,
            optimum_at_limit=False,
            null_h2=0.2,
            kinship="Stage03",
            pca_external_cv=True,
        )
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "mlmm.json"
            path.write_text(json.dumps(data))
            check_audit(path, "mlmm", "Blade", qc, [{"MODEL": "mlmm", "SNP": "a"}])
            for change in (
                dict(sig_snps=["b"]),
                dict(passing_p=["a", "b"]),
                dict(best_step="fwd1"),
                dict(max_forward=11),
                dict(optimum_at_limit=True),
                dict(n_reported=99, n_valid=99, n_invariant=1, invariant_snps=["a"]),
                dict(null_h2=1.5),
            ):
                path.write_text(json.dumps({**data, **change}))
                with self.assertRaises(ValueError):
                    check_audit(path, "mlmm", "Blade", qc)

    def test_unequal_marker_exclusions_fail_the_handoff(self):
        import json
        from tempfile import TemporaryDirectory
        from workflow.gapit import collect_audits

        cfg = {"models": {"mlmm": True, "blink": True}}
        qc = dict(panel_hd_snps=100, bonf_alpha=0.05)
        data = dict(
            trait="Leaf",
            n_panel=100,
            n_reported=99,
            n_valid=99,
            n_invariant=1,
            invariant_snps=["x"],
            n_sig=0,
            sig_snps=[],
            bonf_hd=0.0005,
        )
        with TemporaryDirectory() as tmp:
            paths = {m: Path(tmp) / m for m in cfg["models"]}
            paths["mlmm"].write_text(
                json.dumps(
                    dict(
                        data,
                        model="mlmm",
                        selection="extBIC",
                        selected=[],
                        n_selected=0,
                        n_passing_p=0,
                        passing_p=[],
                        best_step="fwd0",
                        max_forward=1,
                        search_limit_reached=False,
                        optimum_at_limit=False,
                        null_h2=0.5,
                        kinship="Stage03",
                        pca_external_cv=True,
                    )
                )
            )
            for snp in ("x", "y"):
                paths["blink"].write_text(
                    json.dumps(dict(data, model="blink", selection="Kansas", invariant_snps=[snp]))
                )
                if snp == "x":
                    collect_audits(cfg, "Leaf", qc, paths)
                else:
                    with self.assertRaisesRegex(ValueError, "Different BLINK and MLMM"):
                        collect_audits(cfg, "Leaf", qc, paths)

    def test_methods_separate_old_and_high_density(self):
        from types import SimpleNamespace
        from workflow.scripts.stage15.methods import scans

        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        cfg["pipeline_version"] = "4.9.0"
        qc = dict(
            panel_hd_snps=180000,
            panel30k_snps=29999,
            bonf_alpha=0.05,
            sugg_p=0.00001,
            panel_hd_ld_window=100,
            panel_hd_ld_step=50,
            panel_hd_ld_r2=0.3,
        )
        batch = SimpleNamespace(cfg=cfg, qc=qc)
        for text in scans(batch, []):
            for token in ("180,000", "29,999", "MLMM", "extBIC", "Kansas"):
                self.assertIn(token, text)
        cfg["pipeline_version"] = "4.7.0"
        cfg["models"].pop("mlmm")
        del qc["panel_hd_snps"]
        for text in scans(batch, []):
            self.assertNotIn("extBIC", text)
