"""Exercise Stage 05 CLI adapters with actual XLSX and CSV fixtures."""
import csv
import json
from pathlib import Path
import shutil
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
            "bonf_p": 0.025, "bonf_alpha": 0.05, "n_snps_M": 2, "panel30k_snps": 1, "panel_hd_snps": 2,
        }))

    def adapter(self, model, *options, reject=False):
        if model == "farmcpu":
            args = ["T.FarmCPU.csv", "panel.bim", "qc.json", "sig", "audit"]
        else:
            args = ["--bim", "panel.bim", "--out-sig", "sig", "--out-manht", "manht",
                    "--out-audit", "audit", *options]
        result = subprocess.run([sys.executable, SCRIPTS / f"standardize_{model}.py", *args],
                                cwd=self.work, text=True, capture_output=True)
        self.last_stdout = result.stdout
        if reject:
            self.assertNotEqual(result.returncode, 0)
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.work / "sig").open() as fh:
            return list(csv.DictReader(fh, delimiter="\t")), json.loads((self.work / "audit").read_text())

    @unittest.skipUnless(shutil.which("Rscript"), "requires R")
    def test_psock_retries_only_busy_listener_without_changing_seed(self):
        code = """
        source(commandArgs(TRUE)[1])
        set.seed(2026)
        before <- .Random.seed
        busy <- serverSocket(11000L + Sys.getpid() %% 1000L)
        pool <- local_workers(2L)
        stopifnot(identical(before, .Random.seed),
                  length(unique(unlist(parallel::clusterCall(pool, Sys.getpid)))) == 2L,
                  identical(parallel::parLapply(pool, 1:4, sqrt), lapply(1:4, sqrt)))
        parallel::stopCluster(pool)
        close(busy)
        err <- tryCatch(local_workers(0L), error=identity)
        stopifnot(inherits(err, "error"), !identical(conditionCall(err)[[1]], quote(serverSocket)))
        """
        run = subprocess.run(["Rscript", "--vanilla", "-e", code, SCRIPTS.parent / "local_workers.R"],
                             cwd=self.work, capture_output=True, text=True, timeout=60)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("PSOCK listener", run.stderr)

    @unittest.skipUnless(shutil.which("Rscript"), "requires R")
    def test_parallel_blup_preserves_marker_order_and_two_pass_lod(self):
        code = """
        source(commandArgs(TRUE)[1])
        source(commandArgs(TRUE)[2])
        set.seed(6)
        g <- matrix(rnorm(240), nrow=60)
        y <- 4*g[,1] + 4*g[,2] + rnorm(60)
        chr <- c(12, 1, 12, 2)
        # One or two markers per chromosome bypass the abess dependency.
        expect <- c(1L, 3L, 2L, 4L)
        pool <- local_workers(2L)
        parallel::clusterExport(pool, "residual_ss")
        stopifnot(identical(select_by_chr(g, chr, y, pool), expect))
        fit <- function(y,g) rep(1, ncol(g))
        one <- blup_hits(y, g, 3, fit)
        two <- blup_hits(y, g, 3, fit, pool)
        parallel::stopCluster(pool)
        stopifnot(isTRUE(all.equal(one, two, tolerance=1e-12)), identical(one$index, 1:2))
        """
        subprocess.run(["Rscript", "-e", code, SCRIPTS / "blup_model.R", SCRIPTS.parent / "local_workers.R"], cwd=self.work,
                       check=True, timeout=60)

    def fast3(self, sheet="result.Q", p="P value", reject=False):
        wb = Workbook()
        ws = wb.active
        ws.title = sheet
        ws.append(["MarkerID", "Chromosome", "Position (bp)", "LOD", p])
        ws.append(["x", 1, 100, 0.1, 0.999])
        ws.append(["y", 1, 200, 4, 0.00001])
        wb.save(self.work / "result.xlsx")
        (self.work / "midresult.csv").write_text("MarkerID,CHR,POS,pval\nx,1,100,0.999\ny,1,200,0.00001\n")
        return self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", reject=reject)

    def test_fast3_qtn_ignores_translation_but_preserves_missing_and_order(self):
        (self.work / "panel.fam").write_text("a a\nb b\nc c\nd d\n")
        table = self.work / "traits.tsv"
        original = ("Taxa\tWidth\tShift\nc\t3.847134\t-9\nb\tNA\tNA\n"
                    "d\t2.847134\t-10\na\t4.004134\t-8.843\n")
        table.write_text(original)
        series = []
        for trait in ("Width", "Shift"):
            target = self.work / (trait + ".csv")
            result = subprocess.run([sys.executable, SCRIPTS / "prep_fast3_pheno.py",
                                     "panel.fam", table, trait, target], cwd=self.work,
                                    text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            with target.open() as fh:
                header, *rows = csv.reader(fh)
            self.assertEqual(header, ["<Phenotype>", trait])
            self.assertEqual([row[0] for row in rows], list("abcd"))
            self.assertEqual(rows[1][1], "NA")
            values = [float(rows[i][1]) for i in (0, 2, 3)]
            self.assertAlmostEqual(sum(values), 0)
            self.assertAlmostEqual(values[0] - values[1], 0.157)
            self.assertAlmostEqual(values[1] - values[2], 1)
            self.assertIn("mean=", result.stdout)
            series.append(rows)
        self.assertEqual(series[0], series[1])
        self.assertEqual(table.read_text(), original)

    def test_fast3_blank_sheet_needs_confirmed_no_hit_and_all_snps(self):
        wb = Workbook()
        wb.active.title = "result.Q"
        wb.save(self.work / "Height_result.xlsx")
        log = self.work / "fit.log"
        csv_path = self.work / "Height_midresult.csv"
        data = "MarkerID,CHR,POS,pval\nx,1,100,0.5\ny,1,200,0.02\n"
        csv_path.write_text(data)
        completed = "No QTN is detected in Height trait!\nFAST3_QTN_DONE\n"
        args = ["--outdir", ".", "--min-lod", "3", "--fit-log", log]
        for status in ("FAST3_QTN_DONE\n", completed.splitlines()[0], completed.replace("Height", "Other"),
                       "FAST3_QTN_DONE\n" + completed.splitlines()[0] + "\n", completed + completed):
            log.write_text(status)
            self.adapter("fast3_qtn", *args, reject=True)
        log.write_text(completed)
        self.adapter("fast3_qtn", *args, "--trait", "Other", reject=True)
        for bad in (data.split("y,")[0], data.replace("y,1,200", "x,1,100"),
                    data.replace("200", "201"), data.replace("0.02", "NA")):
            csv_path.write_text(bad)
            self.adapter("fast3_qtn", *args, reject=True)
        self.assertFalse((self.work / "sig").exists())
        csv_path.write_text(data)
        rows, audit = self.adapter("fast3_qtn", *args)
        self.assertEqual(rows, [])
        self.assertEqual(audit["result_status"], "NO_QTN")
        self.assertEqual(audit["n_midresult"], 2)
        self.assertEqual(len((self.work / "manht").read_text().splitlines()), 3)

    def test_fast3_completion_is_a_full_log_line_even_in_trait_names(self):
        trait = "FAST3_QTN_DONE"
        book = Workbook()
        book.active.title = "result.Q"
        book.save(self.work / f"{trait}_result.xlsx")
        (self.work / f"{trait}_midresult.csv").write_text("MarkerID,CHR,POS,pval\nx,1,100,0.1\ny,1,200,0.9\n")
        (self.work / "fit").write_text(f"trait {trait}\nNo QTN is detected in {trait} trait!\nFAST3_QTN_DONE\n")
        _, audit = self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--trait", trait, "--fit-log", "fit")
        self.assertEqual(audit["result_status"], "NO_QTN")

    def test_fast3_rejects_hits_with_no_hit_log(self):
        self.fast3()
        (self.work / "fit").write_text("No QTN is detected in Height trait!\nFAST3_QTN_DONE\n")
        self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit", reject=True)

    def test_fast3_exact_p_and_lod(self):
        rows, audit = self.fast3()
        self.assertEqual(audit["n_below_lod"], 1)
        self.assertEqual([r["SNP"] for r in rows], ["y"])
        self.assertAlmostEqual(float(rows[0]["P"]), 1e-5)
        rows, _ = self.fast3(p="Other")
        self.assertEqual(rows[0]["P"], "NA")

    def test_fast3_preserves_model_notices_even_if_the_scan_finishes(self):
        self.fast3()
        (self.work / "fit").write_text("The AIREML doesnot converged, use HE regression to fit MLM\n"
                                       "Iterations finished reach to 250 runs! Bread out the while loop!\n" * 2
                                       + "FAST3_QTN_DONE\n")
        rows, audit = self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit")
        self.assertEqual(audit["fit_notes"], ["HE_FALLBACK", "GAMMA_ITERATION_LIMIT"])
        self.assertEqual((rows, audit["n_sig"], audit["n_withheld_lod"]), ([], 0, 1))
        self.assertEqual(audit["evidence"], "DIAGNOSTIC_ONLY")
        self.assertIn("HE_FALLBACK", self.last_stdout)
        self.assertIn("仅供诊断", self.last_stdout)
        with (self.work / "fast3_qtn.withheld.tsv").open() as stream:
            saved = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(saved), 1)
        self.assertEqual((saved[0]["SNP"], float(saved[0]["LOD"]), saved[0]["Reason"]), ("y", 4., "HE_FALLBACK"))
        self.assertAlmostEqual(float(saved[0]["P"]), 1e-5)
        (self.work / "fit").write_text("The HE regression doesnot converged, the heritability was set to be 50%\n"
                                       "FAST3_QTN_DONE\n")
        rows, audit = self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit")
        self.assertEqual((rows, audit["n_withheld_lod"]), ([], 1))
        self.assertIn("H2_DEFAULTED", audit["fit_notes"])
        (self.work / "fit").write_text("only a partial log\n")
        self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit", reject=True)

    def fit_fast3_log(self, text):
        self.fast3()
        (self.work / "fit").write_text(text + "\nFAST3_QTN_DONE\n")
        return self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit")

    def test_fast3_out_of_range_he_reset_is_diagnostic_only(self):
        rows, audit = self.fit_fast3_log(
            "The AIREML doesnot converged, use HE regression to fit MLM\n"
            "The heritability estimated by HE regression was:  -0.1580305  reset the heritability to be 50%\n"
            "Iterations finished reach to 250 runs! Bread out the while loop!")
        self.assertEqual(audit["fit_notes"], ["HE_FALLBACK", "H2_DEFAULTED", "GAMMA_ITERATION_LIMIT"])
        self.assertEqual((rows, audit["n_sig"], audit["n_withheld_lod"]), ([], 0, 1))
        self.assertGreater(audit["n_manht"], 0)

    def test_fast3_estimated_half_is_not_an_imputed_half(self):
        rows, audit = self.fit_fast3_log(
            "HE regression was used for fitting MLM\nThe heritability estimated by HE regression was: 0.5")
        self.assertEqual(audit["fit_notes"], ["HE_FALLBACK"])
        self.assertEqual((rows, audit["n_withheld_lod"]), ([], 1))

    def test_full_calibration_does_not_restore_he_hits(self):
        self.fast3()
        (self.work / "midresult.csv").write_text("MarkerID,CHR,POS,Freq_Alt,missingRate,Waldst,pval\n"
                                                "x,1,100,.05,.01,.002,.999\ny,1,200,.2,.04,23,.00001\n")
        (self.work / "fit").write_text("FAST3_PILOT_BEGIN\nHE regression was used for fitting MLM\nFAST3_NULL HE_NATIVE\n"
                                       "FAST3_PILOT_END\nFAST3_FULL_CALIBRATION\nFAST3_QTN_DONE\n")
        (self.work / "null_fit.tsv").write_text(
            "Round\tPrevious_E\tPrevious_G\tE\tG\tChange\tStatus\tDecision\tNative_E\tNative_G\tApplied_E\tApplied_G\n"
            "1\t1\t0\t0.9\t0\t0.0520833333333333\tNONPOSITIVE_G\tHE_NATIVE\t0.6\t0.4\t0.6\t0.4\n")
        (self.work / "calibration.tsv").write_text("Class\tUsed\tEligible\tA\tD\tAD\n2\t2\t2\t1\t0\t0\n")
        rows, audit = self.adapter("fast3_qtn", "--outdir", ".", "--min-lod", "4", "--fit-log", "fit",
                                   "--calibration", "full", "--out-withheld", "held.tsv")
        self.assertEqual((rows, audit["n_withheld_lod"], audit["n_manht"]), ([], 1, 2))
        self.assertIn("HE_FALLBACK", (self.work / "held.tsv").read_text())
        rows, audit = self.fit_fast3_log("Perform the inverse nomalization for  Other")
        self.assertEqual((len(rows), audit["evidence"], audit["n_withheld_lod"]), (1, "ELIGIBLE", 0))
        self.assertEqual(len((self.work / "fast3_qtn.withheld.tsv").read_text().splitlines()), 1)

    def test_fast3_nonfinite_cv_is_distinct_from_the_final_gamma(self):
        rows, audit = self.fit_fast3_log(
            "The final CV for Grammar-gamma ratio of variance using 230 runs is -nan\n"
            "The final Grammar-gamma is 0.007389048 0.007357767 0.009765589 0 0.008895708 0")
        self.assertEqual(audit["fit_notes"], ["GAMMA_CV_NONFINITE"])
        self.assertEqual([r["SNP"] for r in rows], ["y"])

    def test_fast3_invalid_final_ratio_can_only_supply_diagnostics(self):
        rows, audit = self.fit_fast3_log("The final Grammar-gamma is  0.007  -Inf 0 0.1 0 0")
        self.assertEqual(audit["fit_notes"], ["GAMMA_NONFINITE"])
        self.assertEqual((rows, audit["n_withheld_lod"]), ([], 1))

    def test_fast3_extreme_finite_gamma_is_reported_without_reclassifying_the_fit(self):
        for gamma in ("-6.861205e+12", "5.118349e+12"):
            rows, audit = self.fit_fast3_log("The final Grammar-gamma is  0.016 0 " + gamma + " 0")
            self.assertIn("GAMMA_EXTREME", audit["fit_notes"])
            self.assertEqual([row["SNP"] for row in rows], ["y"])

    def test_fast3_notice_is_not_triggered_by_trait_names(self):
        rows, audit = self.fit_fast3_log(
            "Start analysis of NA_plot_Inf\nThe final CV for Grammar-gamma ratio of variance using 200 runs is 0\n"
            "The final Grammar-gamma is  1.0e-7 0 0.1 0 0 0")
        self.assertEqual(audit["fit_notes"], [])
        self.assertEqual(len(rows), 1)

    def test_fast3_rejects_other_sheet_and_ambiguous_files(self):
        self.fast3(sheet="result.QE", reject=True)
        (self.work / "old_result.xlsx").touch()
        self.fast3(reject=True)

    def test_blup_filters_by_configured_lod(self):
        (self.work / "intermediate.csv").write_text("RS#,Chromosome,Position,-log10(P)\nx,1,100,0.4\n")
        (self.work / "final_results.csv").write_text(
            "RS#,Chromosome,Position,QTN effect,LOD score\nx,1,100,0.3,3\ny,1,200,1,4\n")
        self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3.5", reject=True)
        rows, audit = self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3.5",
                                   "--original-mrmlm")
        self.assertEqual(audit["n_sig"], 1)
        self.assertEqual((rows[0]["SNP"], rows[0]["P"]), ("y", "NA"))
        self.assertAlmostEqual(float((self.work / "manht").read_text().split()[-1]), 10 ** -0.4)

    @unittest.skipUnless(shutil.which("Rscript"), "requires R")
    def test_unestimable_blup_markers_not_screened(self):
        code = """
        source(commandArgs(TRUE)[1])
        g <- cbind(c(-1,1,0), c(-1,NA,-1), c(0,1,1), c(NA,NA,NA), c(1,0,NA), c(1,1,-1))
        result <- marker_tests(c(0,1,1,0,NaN,2), c(1,1,0,1,1,1), variable_markers(g))
        stopifnot(identical(result$Status, c("OK","MONOMORPHIC","INVALID_VARIANCE",
                  "MONOMORPHIC","INVALID_EFFECT","OK")))
        stopifnot(result$P[1] == 1, all(is.na(result$P[2:5])),
                  abs(result$P[6] - 0.04550026389636) < 1e-12)
        hits <- screen_markers(result$P, rep(1,6), 1:6, 0)
        stopifnot(identical(hits, c(1L,6L)))
        stopifnot(inherits(try(marker_tests(1,0,TRUE),silent=TRUE), "try-error"))
        stopifnot(variance_fit(3e-6,1e-5)=="CONVERGED", variance_fit(2e-5,1e-5)=="NOT_CONVERGED")
        stopifnot(variance_fit(NA_real_,1e-5)=="UNVERIFIED", variance_fit(NULL,1e-5)=="UNVERIFIED")
        """
        result = subprocess.run(["Rscript", "--vanilla", "-e", code, SCRIPTS / "blup_model.R"],
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_blup_status_reaches_audit_and_cannot_become_a_hit(self):
        (self.work / "intermediate.csv").write_text(
            "SNP,CHR,BP,P,Status,Variance_Fit\nx,1,100,NA,INVALID_VARIANCE,CONVERGED\ny,1,200,1,OK,CONVERGED\n")
        result = self.work / "final_results.csv"
        result.write_text("SNP,CHR,BP,Effect,LOD\n")
        rows, audit = self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3")
        self.assertEqual(rows, [])
        self.assertEqual(audit["marker_status"], {"INVALID_VARIANCE": 1, "OK": 1})
        self.assertEqual(audit["variance_fit"], "CONVERGED")
        self.assertEqual(audit["n_manht"], 1)
        result.write_text("SNP,CHR,BP,Effect,LOD\nx,1,100,2,6\n")
        self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3", reject=True)

    def test_blup_unconverged_model_cannot_supply_qtl_support(self):
        inter = self.work / "intermediate.csv"
        inter.write_text("SNP,CHR,BP,P,Status,Variance_Fit\n"
                         "x,1,100,1e-15,OK,NOT_CONVERGED\ny,1,200,1,OK,NOT_CONVERGED\n")
        (self.work / "final_results.csv").write_text("SNP,CHR,BP,Effect,LOD\nx,1,100,2,12\n")
        rows, audit = self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3")
        self.assertEqual(rows, [])
        self.assertEqual((audit["variance_fit"], audit["n_withheld_lod"]), ("NOT_CONVERGED", 1))
        self.assertEqual(audit["n_manht"], 2)
        inter.write_text(inter.read_text().replace("NOT_CONVERGED", "CONVERGED", 1))
        self.adapter("blupmrllm", "--search-root", ".", "--min-lod", "3", reject=True)

    @unittest.skipUnless(shutil.which("Rscript"), "requires R")
    def test_blup_zero_one_and_multiple_hits(self):
        code = """
        source(commandArgs(TRUE)[1])
        set.seed(18)
        g <- matrix(sample(-1:1, 240, replace=TRUE), nrow=80)
        y <- as.matrix(3*g[,1] + 2*g[,2] + rnorm(80))
        fit <- function(y, g) rep(1, ncol(g))
        empty <- blup_hits(y, g, 1000, fit)
        one <- blup_hits(y, g[,1,drop=FALSE], 3, fit)
        many <- blup_hits(y, g, 3, fit)
        stopifnot(nrow(empty) == 0, nrow(one) == 1, identical(many$index, 1:2))
        expected <- length(y)/2 * log10(sum((y-mean(y))^2) / sum(resid(lm(y ~ g[,1]))^2))
        stopifnot(isTRUE(all.equal(one$lod, expected, tolerance=1e-10)))
        # A residual pass may only contribute a previously unselected marker.
        rounds <- 0L
        first <- function(y, g) {
            rounds <<- rounds + 1L
            c(3, rep(0, ncol(g)-1))
        }
        second <- blup_hits(y, g[,1:2,drop=FALSE], 3, first)
        stopifnot(rounds == 2, identical(second$index, 1:2))
        stopifnot(inherits(try(blup_hits(y, g, 3, function(y,g) rep(NA,3)),
                               silent=TRUE), "try-error"))
        """
        result = subprocess.run(["Rscript", "--vanilla", "-e", code, SCRIPTS / "blup_model.R"],
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_blink_preserves_trait_tokens_and_rejects_unknown_source(self):
        for trait in ("Height_StdErr", "Leaf_Filter_GWAS"):
            options = ("--raw", ".", "--trait", trait, "--qc-json", "qc.json")
            stem = f"GAPIT.Association.GWAS_Results.BLINK.{trait}"
            raw = self.work / f"{stem}(Kansas).csv"
            raw.write_text("SNP,Chromosome,Position,P.value\nx,1,100,0.01\n")
            (self.work / f"{stem}_rep(Kansas).csv").write_text(raw.read_text())
            rows, audit = self.adapter("blink", *options)
            self.assertEqual(audit["trait"], trait)
            self.assertEqual(rows[0]["SNP"], "x")
            (self.work / f"{stem}(Unknown).csv").write_text(raw.read_text())
            self.adapter("blink", *options, reject=True)

    def test_blink_uses_panel_not_output_count(self):
        options = ("--raw", ".", "--trait", "T", "--qc-json", "qc.json")
        raw = self.work / "GAPIT.Association.GWAS_Results.BLINK.T(Kansas).csv"
        raw.write_text("SNP,Chromosome,Position,P.value\nx,1,100,0.04\n")
        rows, audit = self.adapter("blink", *options)
        self.assertEqual(rows, [])
        self.assertEqual(audit["bonf_hd"], 0.025)
        self.assertEqual(audit["n_valid"], 1)
        (self.work / "GAPIT.Association.GWAS_Results.BLINK.T(NYC).csv").write_text(raw.read_text())
        rows, audit = self.adapter("blink", *options)
        self.assertEqual(audit["selection"], "Kansas")
        raw.unlink()
        self.adapter("blink", *options, reject=True)

    def test_invariant_markers_only_justify_matching_absences(self):
        options = ("--raw", ".", "--trait", "Blade", "--qc-json", "qc.json")
        (self.work / "BLINK.Kansas.Blade.csv").write_text("SNP,Chromosome,Position,P.value\nx,1,100,0.04\n")
        excluded = self.work / "invariant.tsv"
        excluded.write_text("SNP\tCHR\tBP\tN_Called\tN_Classes\ny\t1\t200\t47\t1\n")
        rows, audit = self.adapter("blink", *options)
        self.assertEqual((rows, audit["bonf_hd"], audit["invariant_snps"]), ([], 0.025, ["y"]))
        for row in ("x\t1\t100\t46\t1", "y\t1\t201\t46\t1", "y\t1\t200\t46\t2"):
            excluded.write_text("SNP\tCHR\tBP\tN_Called\tN_Classes\n"+row+"\n")
            self.adapter("blink", *options, reject=True)

    def test_blink_primary_return_with_zero_signals(self):
        options = ("--raw", ".", "--trait", "Mass", "--qc-json", "qc.json")
        primary = self.work / "BLINK.Kansas.Mass.csv"
        primary.write_text("SNP,Chromosome,Position,P.value,effect\nx,1,100,0.9,1\ny,1,200,0.8,-1\n")
        rows, audit = self.adapter("blink", *options)
        self.assertEqual((rows, audit["selection"], audit["source"], audit["n_valid"]),
                         ([], "Kansas", "GAPIT_primary_return", 2))
        (self.work / "GAPIT.Association.GWAS_Results.BLINK.Mass(NYC).csv").write_text(primary.read_text())
        self.adapter("blink", *options, reject=True)

    def test_farmcpu_audits_every_row_including_nonsignificant_and_unestimable(self):
        path = self.work / "T.FarmCPU.csv"
        header = "SNP,CHROM,POS,REF,ALT,Effect,SE,T.FarmCPU\n"
        x = "x,1,100,T,A,1,0.2,0.9\n"
        y = "y,1,200,A,G,NA,NA,NA\n"
        for data in (x, x+x, x+y+x, x+y.replace("y,", "outside,"), x+y.replace("200","199"),
                     x+y.replace("A,G","G,C"), x+y.rstrip()[:-3]+"\n"):
            path.write_text(header+data)
            self.adapter("farmcpu", reject=True)
        path.write_text(header+x+y)
        rows, audit = self.adapter("farmcpu")
        self.assertEqual((rows, audit["n_valid"], audit["n_tested"]), ([], 1, 2))

    def test_farmcpu_rejects_duplicate_ids_and_case_variant_allele_mismatch(self):
        path = self.work / "T.FarmCPU.csv"
        header = "SNP,CHROM,POS,ref,alt,Effect,SE,T.FarmCPU\n"
        first = "x,1,100,A,T,1,0.2,0.01\n"
        path.write_text(header + first + "y,1,200,C,G,1,0.2,0.8\n")
        self.adapter("farmcpu", reject=True)
        path.write_text(header + first + "y,1,200,A,G,1,0.2,0.8\n")
        rows, audit = self.adapter("farmcpu")
        self.assertTrue(audit["alleles_reported"])
        self.assertEqual(float(rows[0]["BETA"]), -1.0)
        (self.work / "panel.bim").write_text("1 x 0 100 A T\n1 x 0 200 G A\n")
        for p in ["0.001", "0.8", "NA"]:
            path.write_text(header + first + f"x,1,200,A,G,1,0.2,{p}\n")
            self.adapter("farmcpu", reject=True)

    def test_farmcpu_negative_p_and_conflicting_coordinates(self):
        path = self.work / "T.FarmCPU.csv"
        header = "SNP,CHROM,POS,Effect,SE,T.FarmCPU\n"
        for record in ("x,1,100,1,0.2,-0.2", "x,2,200,1,0.2,0.01"):
            path.write_text(header + record + "\n")
            self.adapter("farmcpu", reject=True)
        path.write_text(header + "x,1,100,1,0.2,0.01\ny,1,200,1,0.2,0.9\n")
        rows, _ = self.adapter("farmcpu")
        self.assertEqual((rows[0]["A1"], rows[0]["A2"]), ("A", "T"))

    def test_farmcpu_reversed_alleles(self):
        path = self.work / "T.FarmCPU.csv"
        path.write_text("SNP,CHROM,POS,REF,ALT,Effect,SE,T.FarmCPU\nx,1,100,A,T,1,0.2,0.01\ny,1,200,A,G,1,0.2,0.9\n")
        rows, audit = self.adapter("farmcpu")
        self.assertEqual((rows[0]["A1"], float(rows[0]["BETA"])), ("A", -1))
        self.assertEqual(audit["n_flipped"], 1)
