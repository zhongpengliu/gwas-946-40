"""Regression cases with new quantitative trait names and v4.6 result contracts."""
from pathlib import Path
import tempfile
import unittest

from workflow.scripts.stage02.align_curated_phenotypes import validate_traits
from workflow.scripts.stage15.options import custom_loci, select_traits


class TraitNames(unittest.TestCase):
    def test_no_periodic_wildcards_reach_snakemake(self):
        validate_traits(["T" + "ac" * 19, "T" + "b" * 98 + "q"])
        for trait in ["X" + "0" * 30, "ab" * 20, "A" + "b" * 99]:
            with self.subTest(trait=trait), self.assertRaisesRegex(ValueError, "periodic"):
                validate_traits([trait])

    def test_all_name_and_chromosome_shorthand(self):
        names = ["ALL", "Chr2", "Yield"]
        self.assertEqual(select_traits("ALL", names), ["ALL"])
        self.assertEqual(select_traits(None, names), names)
        self.assertEqual(select_traits("ALL", names[1:]), names[1:])
        # Two fields and explicit Chr-prefixes are unambiguous.
        self.assertEqual(custom_loci("Chr2:120", names, 150), [(t, 2, 120, 150) for t in names])
        self.assertEqual(custom_loci("Chr2:Chr3:120", names, 150), [("Chr2", 3, 120, 150)])
        self.assertEqual(custom_loci("2:3:120", names, 150), [(t, 2, 3, 120) for t in names])
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            custom_loci("Chr2:3:120", names, 150)



class NullModel(unittest.TestCase):
    def test_ai_preserves_the_start_and_all_stop_conditions(self):
        import shutil
        import subprocess
        if not shutil.which("Rscript"):
            self.skipTest("needs R")
        source = Path(__file__).resolve().parents[1]/"workflow/scripts/stage05/fast3_null.R"
        script = """
        source(commandArgs(TRUE)[1])
        old <- c(75,0)
        updates <- list(c(62,.54),c(30,89),c(29.9,89.4))
        i <- 0L
        run <- ai_iterations(old,function(x) {
            i <<- i+1L
            updates[[i]]
        })
        stopifnot(nrow(run)==3,run$Change[1]>.96,run$Status[3]=="CONVERGED",
                  all(run$Previous_G==c(0,.54,89)),all(old==c(75,0)))
        constant <- function(cur) ai_iterations(c(1,0),function(x) cur)
        stopifnot(constant(c(.7,0))$Status=="NONPOSITIVE_G",
                  tail(constant(c(1,1e-5))$Status,1)=="SMALL_G",
                  tail(constant(c(2,2))$Status,1)=="EQUAL",
                  constant(c(3100,90))$Status=="LARGE",
                  inherits(try(constant(c(1,NaN)),silent=TRUE),"try-error"))
        oscillate <- ai_iterations(c(1,2),function(x) rev(x))
        stopifnot(nrow(oscillate)==20,tail(oscillate$Status,1)=="ITERATION_LIMIT")
        """
        subprocess.run(["Rscript","--vanilla","-e",script,str(source)], check=True)

    def test_null_history_requires_real_convergence_or_he(self):
        from workflow.fast3 import null_summary
        def row(i, old, new, status):
            delta=max(abs(a-b)/(abs(a)+abs(b)+.02) for a,b in zip(old,new))
            return dict(Round=i,Previous_E=old[0],Previous_G=old[1],E=new[0],G=new[1],
                        Change=delta,Status=status)
        a=row(1,(1,0),(.8,.1),"CONTINUE")
        b=row(2,(.8,.1),(.8,.101),"CONVERGED")
        self.assertEqual(null_summary([a,b],"AI_CHECKED",[])["rounds"],2)
        he=row(1,(1,0),(.7,0),"NONPOSITIVE_G")
        self.assertEqual(null_summary([he],"HE_NATIVE",["HE_FALLBACK"])["rounds"],1)
        for rows,decision,notes in [
              ([dict(a,Status="CONVERGED")],"AI_CHECKED",[]),
              ([dict(a,Change=0),b],"AI_CHECKED",[]),
              ([a,dict(b,Previous_E=.73)],"AI_CHECKED",[]),
              ([he],"AI_CHECKED",[]),([], "AI_CHECKED",[]),
              ([he],"HE_NATIVE",[]),([a,b],"AI_CHECKED",["HE_FALLBACK"]),
              ([a,dict(b,G="NaN")],"AI_CHECKED",[])]:
            with self.subTest(rows=rows),self.assertRaises(ValueError):
                null_summary(rows,decision,notes)


    def test_ai_checks_variances_used_for_scanning(self):
        from workflow.fast3 import null_record
        rows = [dict(Round=1,Previous_E=1,Previous_G=0,E=0.7,G=0.2,
                     Change=0.2/0.22,Status="CONTINUE"),
                dict(Round=2,Previous_E=0.7,Previous_G=0.2,E=0.69,G=0.2,
                     Change=0.01/1.41,Status="CONVERGED")]
        for r in rows:
            r.update(Native_E=0.7,Native_G=0.2,Applied_E=0.69,Applied_G=0.2,Decision="AI_CHECKED")
        self.assertEqual(null_record(rows,[])["applied"],[0.69,0.2])
        for r in rows:
            r["Applied_E"]=0.7
        with self.assertRaisesRegex(ValueError,"wrong AI"):
            null_record(rows,[])
        for r in rows:
            r["Decision"]="HE_AFTER_AI"
        with self.assertRaisesRegex(ValueError,"after convergence"):
            null_record(rows,["HE_FALLBACK"])

    def test_ai_diagnostic_distinguishes_reference_and_checked_fit(self):
        from workflow.fast3 import null_message
        from workflow.scripts.stage15.source import fast3_summary
        from workflow.scripts.stage15.report import fit_warnings
        for label in ("HE_NATIVE","HE_AFTER_AI"):
            fit = dict(decision=label, rounds=3, change=.19, status="NONPOSITIVE_G")
            mf = dict(fast3_null_fit=fit,fast3_fit_notes=["HE_FALLBACK"],fast3_result="TABLE",
                      fast3_evidence="DIAGNOSTIC_ONLY",fast3_n_sig=0,fast3_n_withheld_lod=13)
            row = fast3_summary(mf)
            self.assertEqual(row["Fast3_AI_Rounds"],3)
            self.assertIn(null_message(fit), " ".join(fit_warnings("NewTrait",row)))
        self.assertIn("提前",null_message({"decision":"NATIVE_CONTROL"}))


class Calibration(unittest.TestCase):
    def test_fast3_native_scale_and_he_are_reported_separately(self):
        from workflow.fast3 import fit_notes, pilot_notes, usable
        from workflow.scripts.stage12.write_final_report import fit_summary
        from workflow.scripts.stage15.source import fast3_summary
        from workflow.scripts.stage15.report import fit_warnings
        with tempfile.TemporaryDirectory() as folder:
            log = Path(folder) / "fit.log"
            # 3.0 writes "nomalization". Accept a corrected spelling as well.
            for word in ("nomalization", "normalization"):
                log.write_text("FAST3_PILOT_BEGIN\n"
                               f"Perform the inverse {word} for  NewTrait\n"
                               "The AIREML doesnot converged, use HE regression to fit MLM\n"
                               "Iterations finished reach to 250 runs!\nFAST3_PILOT_END\n"
                               "FAST3_FULL_CALIBRATION\nFAST3_QTN_DONE\n")
                self.assertEqual(pilot_notes(log), ["GAMMA_ITERATION_LIMIT"])
                self.assertCountEqual(fit_notes(log), ["HE_FALLBACK", "RANK_INT"])
                evidence = dict(blup_variance_fit="DISABLED", remmax_variance_fit="DISABLED",
                                fast3_result="TABLE", fast3_fit_notes=fit_notes(log),
                                fast3_calibration="full", fast3_pilot_notes=pilot_notes(log),
                                fast3_evidence="DIAGNOSTIC_ONLY", fast3_n_sig=0, fast3_n_withheld_lod=7,
                                fast3_calibration_rows=[])
                for msg in ("".join(fit_summary(evidence)),
                            " ".join(fit_warnings("NewTrait", fast3_summary(evidence)))):
                    self.assertIn("秩逆正态", msg)
                    self.assertIn("HEseed", msg)
                    self.assertIn("7 条 LOD 命中仅供诊断", msg)
                    self.assertIn("GAMMA_ITERATION_LIMIT", msg)
            log.write_text("Perform the inverse nomalization for  NewTrait\nFAST3_QTN_DONE\n")
            self.assertEqual(fit_notes(log), ["RANK_INT"])
            self.assertTrue(usable(fit_notes(log)))
            log.write_text("Start column named RANK_INT\nFAST3_QTN_DONE\n")
            self.assertEqual(fit_notes(log), [])

    def test_he_calls_cannot_leak_into_consensus(self):
        from workflow.fast3 import check_consensus_input
        audit = dict(model="fast3_qtn", result_status="TABLE", evidence="DIAGNOSTIC_ONLY",
                     fit_notes=["HE_FALLBACK"], n_sig=0, n_withheld_lod=1, min_lod=4)
        with tempfile.TemporaryDirectory() as d:
            held = Path(d) / "held.tsv"
            held.write_text("SNP\tMODEL\tLOD\tReason\ny\tfast3_qtn\t4\tHE_FALLBACK\n")
            check_consensus_input(audit, held, [{"MODEL": "blink"}])
            with self.assertRaisesRegex(ValueError, "consensus input"):
                check_consensus_input(audit, held, [{"MODEL": "fast3_qtn"}])
            held.write_text("SNP\tMODEL\tLOD\tReason\n")
            with self.assertRaisesRegex(ValueError, "diagnostic rows"):
                check_consensus_input(audit, held, [])
            audit.update(result_status="NO_QTN", n_withheld_lod=0)
            check_consensus_input(audit, held, [])

    def test_fitted_and_discarded_warnings_are_separate(self):
        from workflow.fast3 import fit_notes, pilot_notes, usable
        with tempfile.TemporaryDirectory() as folder:
            log = Path(folder) / "fit.log"
            log.write_text("FAST3_PILOT_BEGIN\nuse HE regression to fit MLM\n"
                           "Iterations finished reach to 250 runs!\n"
                           "The final CV for Grammar-gamma using 200 runs is -nan\n"
                           "The final Grammar-gamma is NaN\nFAST3_PILOT_END\n"
                           "FAST3_FULL_CALIBRATION\nFAST3_DIAGNOSTIC GAMMA_FEW_MARKERS\n"
                           "The final Grammar-gamma is 0.011 0.02 0.009\nFAST3_QTN_DONE\n")
            self.assertEqual(fit_notes(log), ["HE_FALLBACK", "GAMMA_FEW_MARKERS"])
            self.assertEqual(pilot_notes(log), ["GAMMA_ITERATION_LIMIT", "GAMMA_CV_NONFINITE", "GAMMA_NONFINITE"])
            self.assertFalse(usable(fit_notes(log)))
            log.write_text(log.read_text().replace("FAST3_PILOT_END", ""))
            with self.assertRaises(ValueError):
                fit_notes(log)

    def test_marker_support_and_full_ratio_aggregation(self):
        import shutil
        import subprocess
        if not shutil.which("Rscript"):
            self.skipTest("Rscript required")
        src = Path(__file__).resolve().parents[1] / "workflow/scripts/stage05/fast3_calibration.R"
        code = """
source(commandArgs(TRUE)[1])
# Five samples observed out of six. Missing PLINK code = 1.
genotypes <- rbind(c(0,0,2,3,1,3),c(0,0,3,3,2,0),c(0,0,3,3,1,2),
                   c(0,0,3,3,1,3),c(0,0,2,1,1,3))
raw <- as.raw(apply(genotypes,1,function(g)
  as.vector(crossprod(c(1,4,16,64),matrix(c(g,0,0),4)))))
writeBin(c(as.raw(c(108,27,1)),raw),"a.bed")
support <- marker_support("a.bed",1,5,6,1:5,c(3,3,3,2,3))
stopifnot(identical(as.logical(support), c(TRUE,FALSE,FALSE,TRUE,FALSE)))
stopifnot(identical(as.logical(marker_support("a.bed",2,4,6,1:5,c(3,3,2))),c(FALSE,FALSE,TRUE)))
# Correct marker weighting, including a small chromosome. No equal weighting of chunks.
sums <- data.frame(Chr=c(1,1,2,2),Class=c(3,3,3,2),Eligible=c(3,2,2,4),
                   Used=c(2,1,1,4),A=c(1,1,2,3),D=c(2,1,1,0),AD=c(.1,.2,.1,0))
x <- pool_ratios(sums)
stopifnot(isTRUE(all.equal(unname(x$table),rbind(c(1,1,.1),c(.75,0,0)))))
stopifnot(all(x$summary$Used==4), x$summary$Eligible[1]==7)
stopifnot(isTRUE(all.equal(x$summary$MaxDropChrA[1],1)))
stopifnot(inherits(try(pool_ratios(transform(sums, Used=0)),silent=TRUE),"try-error"))
stopifnot(inherits(try(pool_ratios(transform(sums, AD=NaN)),silent=TRUE),"try-error"))
"""
        with tempfile.TemporaryDirectory() as work:
            subprocess.run(["Rscript", "--vanilla", "-e", code, str(src)], cwd=work, check=True)


class Profile(unittest.TestCase):
    def test_profile_against_direct_bounded_mle(self):
        import numpy as np
        from scipy.optimize import minimize
        from workflow.scripts.stage09.variance_profile import solve_variances
        rng = np.random.default_rng(460)
        for n, p in ((350, 28), (90, 187), (60, 3)):
            for scale in (.2, 1., 10.):
                eigen = np.r_[rng.uniform(2., 2*n, min(n,p)), np.zeros(max(p-n,0))]
                u = rng.normal(size=p)*np.sqrt(eigen*scale)
                term = rng.uniform(size=p)*scale*.0002*eigen
                def loss(x):
                    s, t = x[0], x[1]/p
                    v = s+t*eigen
                    return (.5*(n-p)*np.log(s)+.5*n*scale/s+
                            np.sum(.5*np.log(v)+(term-.5*t/s*u**2)/v))
                bounds = [(.2*scale,1.2*scale), (p*1e-12,1.2*scale)]
                direct = min(minimize(loss, np.array(x)*scale, bounds=bounds).fun
                             for x in ((1,0),(.45,.1),(.5,1.1)))
                s, t, residual = solve_variances(n, eigen, u, term, scale)
                self.assertLessEqual(loss([s,p*t]), direct+1e-7)
                self.assertLess(residual, 2e-5)
                self.assertTrue(.2*scale <= s <= 1.2*scale and 1e-12 <= t <= 1.2*scale/p)
        with self.assertRaises(ValueError):
            solve_variances(4, np.ones(3), np.full(3, np.nan), np.zeros(3), 1.)

    def test_upstream_sweeps_must_be_stable_after_variance_changes(self):
        import numpy as np
        from types import SimpleNamespace
        from workflow.scripts.stage09.run_susie_inf_psd import fit_susie
        calls = []
        def sweep(z, scale, n, effects, **kw):
            self.assertFalse(kw["est_tausq"] or kw["est_sigmasq"])
            self.assertEqual(kw["maxiter"], 1)
            calls.append(kw["sigmasq"])
            prob = .5 if len(calls)==1 else .6
            return dict(PIP=np.array([[prob],[1-prob]]), mu=np.zeros((2,1)), ssq=np.array([.02]),
                        omega=np.full((2,1),500.), converged=True)
        args = SimpleNamespace(solver="profile", method="MLE", L=1, meansq=1.)
        fit, _, notes = fit_susie(sweep, np.array([4.,0.]), np.eye(2), 40, args, "fixture")
        self.assertTrue(fit["converged"])
        self.assertGreaterEqual(len(calls), 4)
        self.assertGreaterEqual(fit["diagnostics"]["stable_sweeps"], 3)
        self.assertFalse(notes)

    def test_small_early_changes_do_not_stop_the_profile_fit(self):
        import numpy as np
        from workflow.scripts.stage09.variance_profile import fit_profile

        # A slow drift can pass the 1e-3 check before the effect settles.
        steps = iter([.5, .5002, .5004, .5007, .5011, .51])
        def sweep(*args, **kw):
            p = next(steps, .51)
            return dict(PIP=np.array([[p], [1-p]]), mu=np.zeros((2, 1)), ssq=np.array([.02]),
                        omega=np.full((2, 1), 500.))
        fit = fit_profile(sweep, np.zeros(2), np.eye(2), 40, 1, 1.)
        self.assertTrue(fit["converged"])
        self.assertAlmostEqual(fit["PIP"][0, 0], .51)
        self.assertGreaterEqual(fit["diagnostics"]["iterations"], 9)
        self.assertEqual(fit["diagnostics"]["stable_sweeps"], 3)

    def test_joint_pip_drift_and_a_short_budget_withhold_convergence(self):
        import numpy as np
        from workflow.scripts.stage09.variance_profile import fit_profile
        calls = []
        def sweep(*args, **kw):
            calls.append(kw["PIP_tol"])
            p = .01 + len(calls)*5e-8
            return dict(PIP=np.tile([[p], [1-p]], (1, 5)), mu=np.zeros((2, 5)),
                        ssq=np.full(5, .02), omega=np.full((2, 5), 500.))
        fit = fit_profile(sweep, np.zeros(2), np.eye(2), 40, 5, 1., limit=8)
        self.assertEqual(calls, [1e-7]*8)
        self.assertFalse(fit["converged"])
        self.assertGreater(fit["diagnostics"]["pip_delta"], 1e-7)
        self.assertEqual(fit["diagnostics"]["stable_sweeps"], 0)

    def test_identical_predictors_use_fixed_order_only_when_coverage_is_preserved(self):
        import numpy as np
        from workflow.scripts.stage09.variance_profile import stable_sets, boundary_ties
        X = np.array([[-1,-1,-1,1],[1,1,1,-1.],[0,0,0,0]])
        names = ["lead","earlier","later","tail"]
        mat = np.array([[.9],[.04-1e-15],[.04+1e-15],[.02]])
        cs = stable_sets(mat, [[0,2]], X, [100,110,120,140], .93)
        self.assertEqual(cs, [[0,1]])
        self.assertEqual(boundary_ties(mat,cs,names,.93)[0]["outside"], ["later"])
        self.assertEqual(stable_sets(mat, [[0,2]], X, [100,110,120,140], .94), [[0,2]])
        X[0,2] = 0
        self.assertEqual(stable_sets(mat, [[0,2]], X, [100,110,120,140], .93), [[0,2]])

    def test_credible_set_boundary_is_disclosed(self):
        import numpy as np
        from workflow.scripts.stage09.variance_profile import boundary_ties
        mat = np.array([[.90], [.04], [.04], [.02]])
        ties = boundary_ties(mat, [[0,2]], ["a","b","c","d"], .94)
        self.assertEqual(ties[0]["inside"], ["c"])
        self.assertEqual(ties[0]["outside"], ["b"])
        self.assertEqual(boundary_ties(mat, [[0,1,2]], ["a","b","c","d"], .95), [])


class Reporting(unittest.TestCase):
    def test_legacy_digest_never_acquires_new_solver_or_calibration_fields(self):
        import yaml
        from workflow.models import validate_models
        from workflow.scripts.stage12.delivery import effective_digest
        root = Path(__file__).resolve().parents[1]
        for version in ("4.4.0", "4.5.0"):
            old = yaml.safe_load((root/"config/config.yaml").read_text())
            old["pipeline_version"] = version
            old["traits"]["gwas_traits"]=["Novel"]
            old["consensus"]["study_wide_n_traits"]=1
            validate_models(old)
            old["finemapping"].pop("solver")
            old["fast3"].pop("calibration")
            saved = effective_digest(old)
            validate_models(old)
            self.assertEqual(effective_digest(old),saved)

    def test_profile_diagnostics_and_ties_are_checked(self):
        from workflow.scripts.stage12.delivery import window_notes
        from workflow.scripts.stage12.write_final_report import finemapping_report
        settings = dict(solver="profile", method="MLE", meansq=1.)
        meta = dict(status="OK", n_snps=3, converged=True, solver="profile", sigmasq=1., tausq=.03,
                    z_ld_ratio=.7, solver_warnings=[], boundary_ties=[dict(inside=["a"], outside=["b"], cs="CS1")])
        with self.assertRaises(ValueError):
            window_notes(meta,settings)
        meta["solver_diagnostics"] = dict(stable_sweeps=2, iterations=4, max_projected_score=1e-10,
                                          pip_delta=1e-5, scaled_variance_delta=1e-6)
        with self.assertRaises(ValueError):
            window_notes(meta,settings)
        meta["solver_diagnostics"].update(stable_sweeps=3, pip_delta=1e-8, scaled_variance_delta=2e-8)
        notes = window_notes(meta,settings)
        self.assertIn("CS_BOUNDARY_TIE", notes)
        report = finemapping_report([dict(meta, notes=notes, window="w", QTL_ID="q")])
        self.assertIn("CS1",report)
        self.assertIn("b",report)
        for key in ("pip_delta", "scaled_variance_delta"):
            previous = meta["solver_diagnostics"][key]
            meta["solver_diagnostics"][key] = 1e-7
            with self.assertRaises(ValueError):
                window_notes(meta,settings)
            meta["solver_diagnostics"][key] = previous
        meta["solver_diagnostics"]["stable_sweeps"] = 2
        with self.assertRaises(ValueError):
            window_notes(meta,settings)

    def test_pilot_and_active_notes_in_plot_summary(self):
        from workflow.scripts.stage15.source import fast3_summary
        from workflow.scripts.stage15.report import fit_warnings
        old = dict(fast3_result="TABLE", fast3_fit_notes=["GAMMA_ITERATION_LIMIT"])
        row = fast3_summary(old)
        self.assertEqual(row["Fast3_Evidence"], "NOT_RECORDED")
        self.assertEqual(row["Fast3_Notes"],"GAMMA_ITERATION_LIMIT")
        self.assertIn("GAMMA_ITERATION_LIMIT"," ".join(fit_warnings("Height",row)))
        new = dict(old,fast3_fit_notes=[],fast3_calibration="full",fast3_pilot_notes=old["fast3_fit_notes"])
        row = fast3_summary(new)
        self.assertEqual(row["Fast3_Notes"], "NONE_REPORTED")
        self.assertEqual(row["Fast3_Pilot_Notes"], "GAMMA_ITERATION_LIMIT")
        self.assertTrue(any("未用于" in w for w in fit_warnings("Height",row)))


class PlotInputs(unittest.TestCase):
    def test_catalog_is_annotation_only_and_all_symbols_are_selectable(self):
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.manhattan import chosen
        from workflow.scripts.downstream.integrate_known_genes_and_candidates import priority_class
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"catalog.tsv"
            path.write_text("MSUID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\tTrait\tQTL_ID\tMin_P\n"
                            "G1\tPrim | Alt; Syn\tHeight\t1\t1\t10\tMalicious\tQ9\t0.25\n")
            opts = choices(dict(known_genes=path,pin_labels="Alt"),["A"],["gemma_lmm"])
            atlas = Atlas(opts,["s"],{"s":"I"})
            self.assertFalse(set(atlas.known["G1"]) & {"Trait","QTL_ID","Min_P"})
            q = dict(Trait="A",CHR="1",Start="1",End="10",QTL_ID="Q2",Status="OK",
                     Plot_Tier_Key="Tier 1", Model_Peak_mlogP=5.,Model_Peak_GX=50)
            q["Matched_Known_Gene"], q["All_Known_Genes_50kb"] = atlas.symbols(q,5)
            self.assertEqual(chosen([q],opts,2)[0][3],"Alt")
            self.assertEqual(priority_class(True,1e-6,1e-4,4,2),"Catalog_Hit")

    def test_raster_exports_are_real_files(self):
        from PIL import Image
        from workflow.scripts.stage15.style import save, plt
        from workflow.scripts.stage15.options import choices
        opts = choices(dict(formats="tif,tiff,jpg,jpeg",dpi=100),["A"],["gemma_lmm"])
        with tempfile.TemporaryDirectory() as root:
            fig, ax = plt.subplots(figsize=(3.,2.))
            ax.plot([0,1],[2,3])
            save(fig,Path(root)/"Plot.1",opts)
            for ext in opts.formats:
                with Image.open(Path(root)/("Plot.1."+ext)) as fp:
                    self.assertEqual(fp.format, "JPEG" if ext[0]=="j" else "TIFF")
                    fp.verify()

    def test_long_score_titles_leave_space_for_the_next_panel(self):
        from types import SimpleNamespace
        import numpy as np
        import pandas as pd
        from workflow.scripts.stage15.materials import score_axis
        from workflow.scripts.stage15.style import plt
        name = "QuantitativeTrait" + "0123456789" * 8
        data = pd.DataFrame({"n_fav": np.repeat([0, 1], 6), "y": np.arange(12)})
        item = SimpleNamespace(observations=data, slope=6., intercept=2.5, n_loci=1,
                               correlation=.8, cv_r2=.3)
        atlas = SimpleNamespace(direction=lambda t:"increasing", opts=SimpleNamespace(traits=[name]))
        fig,axes = plt.subplots(1, 2, figsize=(10,4))
        try:
            for ax,panels in zip(axes, [{name:item}, {}]):
                score_axis(ax, name, panels, {"CV5_Signed_R2":".3", "Status":"NO_USABLE_LOCI"}, atlas)
            fig.canvas.draw()
            for ax in axes:
                labels = [t for t in ax.get_children() if hasattr(t,"get_text") and "Quant" in t.get_text()]
                self.assertEqual(len(labels), 1)
                self.assertLessEqual(labels[0].get_window_extent().width, ax.bbox.width)
            self.assertIn("R²", axes[0].get_title(loc="left"))
        finally:
            plt.close(fig)

    def test_material_columns_and_fractional_score(self):
        import numpy as np
        import pandas as pd
        from workflow.scripts.downstream.pyramiding import score_tables
        from workflow.scripts.stage15.materials import score_columns
        import warnings
        names = ["Composite_Elite_Index","Composite_Score"] + [f"Trial{i}" for i in range(39)]
        ids = [f"ID{i}" for i in range(90)]
        meta = pd.DataFrame({"Taxa":ids,"品种名":ids,"亚种":"Indica","Z编号":ids})
        gt = pd.DataFrame({"A":[0,1,2]*30},index=ids)
        ph = pd.DataFrame({"Taxa":ids, **{n:gt.A.to_numpy()*.12345 for n in names}})
        loci = [dict(Trait=t,QTL_ID="A",Rep_SNP="A",CHR=1,Min_P="1e-10",Rep_BP=20) for t in names]
        with warnings.catch_warnings():
            warnings.simplefilter("error", pd.errors.PerformanceWarning)
            score, fields, top, audit, panels = score_tables(loci, ph, meta, gt, {"A":("A","G")},
                                                            [(t,t,1) for t in names], 2026, 1, names)
        score.columns = score_columns(score.columns)
        self.assertTrue(score.columns.is_unique)
        for t in names:
            np.testing.assert_allclose(score.loc[ids,t+"_Continuous_Score"],gt.A/2)
            np.testing.assert_allclose(score.loc[ids,t+"_Pheno"],gt.A*.12345)
            self.assertIn(t+"_Score(/1)",score)
        self.assertIn("Continuous_Score",fields)


class VariantContext(unittest.TestCase):
    def test_primary_transcript_prefers_dot_one_even_when_it_is_not_first(self):
        from workflow.scripts.stage15.local_data import gene_models
        with tempfile.TemporaryDirectory() as root:
            path=Path(root)/"model.gff3"
            path.write_text("Chr1\tmsu\tgene\t10\t200\t.\t+\t.\tID=Gene\n"
                            "Chr1\tmsu\tmRNA\t10\t200\t.\t+\t.\tID=Gene.2;Parent=Gene\n"
                            "Chr1\tmsu\texon\t20\t40\t.\t+\t.\tParent=Gene.2\n"
                            "Chr1\tmsu\tmRNA\t10\t200\t.\t+\t.\tID=Gene.1;Parent=Gene\n"
                            "Chr1\tmsu\texon\t60\t80\t.\t+\t.\tParent=Gene.1,Gene.2\n")
            g=gene_models(path,[(1,30,110)])["Gene"]
            self.assertEqual(g["Primary_Transcript"], "Gene.1")
            self.assertEqual(g["primary_exons"], [(60,80)])
            self.assertEqual(g["exons"], [(20,40),(60,80)])

    def test_coverage_and_transcript_impact_are_independent(self):
        from workflow.scripts.stage15.variant_context import Coverage, consequences
        with tempfile.TemporaryDirectory() as root:
            bed=Path(root)/"windows.bed"
            bed.write_text("Chr2\t9\t20\tA\nChr2\t12\t26\tB\nChr2\t26\t33\tC\n")
            c=Coverage(bed)
            self.assertEqual(c.status(2,10,33), "FULL")
            self.assertEqual(c.status(2,9,33), "PARTIAL")
            self.assertEqual(c.status(2,1,9), "NONE")
            self.assertEqual(c.status(1,20,30), "NONE")
        info="ANN=A|missense_variant|MODERATE|G|G|transcript|G.1|||c.4A>G|p.A2B,A|stop_gained|HIGH|G|G|transcript|G.2|||c.4A>G|p.A2*"
        rows=list(consequences(2,110,"s","G","A",info))
        self.assertEqual([r["Transcript"] for r in rows],["G.1","G.2"])
        self.assertEqual([r["Change"] for r in rows],["p.A2B","p.A2*"])


class TranscriptLabels(unittest.TestCase):
    def test_paginated_labels_never_mix_other_transcripts(self):
        from workflow.scripts.stage15.transcripts import draw_transcripts
        from workflow.scripts.stage15.options import choices
        opts=choices(dict(formats="svg"),["Novel"],["gemma_lmm"])
        g=dict(Gene_ID="G",Primary_Transcript="G.1",primary_exons=[(2,7),(16,37)],CHR=1,
               Strand="+",Start=2,End=37,SnpEff_Coverage="FULL",Known_Symbol="Gene")
        rows=[dict(BP=10+i,Transcript_Role="Primary",Change=f"p.A{i}B",Effect="missense_variant",
                   Impact="MODERATE",Distance_From_Anchor_BP=i) for i in range(10)]
        with tempfile.TemporaryDirectory() as root:
            draw_transcripts([g],{"G":rows+[dict(rows[0],Transcript_Role="Other",Change="otherTx")]},
                             "Novel","anchor",Path(root),opts)
            art="\n".join(path.read_text() for path in Path(root).glob("*.svg"))
            for row in rows:
                self.assertIn(row["Change"],art)
            self.assertNotIn("otherTx",art)
            self.assertIn("missense",art)
            self.assertIn("G.1",art)


class LegacyPanels(unittest.TestCase):
    def test_requested_mlm_marker_gets_a1_effect_and_ci_or_explicit_gap(self):
        from workflow.scripts.stage15.forest import estimates
        from workflow.scripts.stage15.genome import Panel, Scan
        from workflow.scripts.stage15.options import choices
        import numpy as np
        with tempfile.TemporaryDirectory() as root:
            prefix=Path(root)/"geno"
            prefix.with_suffix(".bim").write_text("2 a 0 20 C G\n2 b 0 50 T A\n2 c 0 90 T C\n")
            panel=Panel(prefix,5,3)
            scan=Scan(np.array([.2,.1,np.nan]),np.array([-.5,.3,np.nan]),np.array([.2,np.nan,np.nan]),1)
            opts=choices(dict(plots="forest",forest_snps="b,a,c"),["Nova"],["rmvp_mlm","gemma_lmm"])
            a,b,c=estimates(opts.forest_snps,"Nova",panel,scan)
            self.assertEqual([a["Status"],b["Status"],c["Status"]],["NO_SE","OK","NOT_TESTED"])
            self.assertEqual((b["A1"],b["A2"],b["BETA"]),("C","G",-.5))
            self.assertAlmostEqual(b["Lower95"],-.892)
            self.assertAlmostEqual(b["Upper95"],-.108)
            with self.assertRaises(ValueError):
                estimates(["unknown"],"Nova",panel,scan)
            with self.assertRaises(ValueError):
                choices(dict(plots="forest",forest_snps="a,a"),["Nova"],["rmvp_mlm","gemma_lmm"])

    def test_gene_midpoint_search_is_independent_of_qtl_peak(self):
        from workflow.scripts.stage15.catalog_view import candidate_peaks
        from workflow.scripts.stage15.genome import Panel, Scan
        import numpy as np
        with tempfile.TemporaryDirectory() as root:
            prefix=Path(root)/"geno"
            prefix.with_suffix(".bim").write_text("2 a 0 200 C G\n2 b 0 150200 T A\n2 c 0 150201 T C\n")
            panel=Panel(prefix,5,3)
            scan=Scan(np.array([.003,1e-6,1e-10]),None,None,2)
            gene=dict(Trait="Rice",QTL_ID="q",Gene_ID="g",CHR=2,Start=160,End=240,Priority_Class="Novel_Star_TierA")
            row,=candidate_peaks([gene],panel,scan)
            self.assertEqual((row["SNP"],row["BP"],row["P"]),("b",150200,1e-6))
            scan.p[:]=.1
            row,=candidate_peaks([gene],panel,scan)
            self.assertEqual(row["Status"],"NO_MARKER_P_LE_0.01")
            self.assertEqual(row["P"],"NA")

    def test_catalog_draws_actual_qtl_peak_not_the_flank_or_rep(self):
        from workflow.scripts.stage15.catalog_view import catalog_track
        from workflow.scripts.stage15.genome import Panel, Scan
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.manhattan import single
        from workflow.scripts.stage15.render import requested_models
        from types import SimpleNamespace
        import numpy as np
        opts=choices(dict(plots="catalog",pin_labels="alias",formats="svg"),["Nova"],["rmvp_mlm","gemma_lmm"])
        self.assertEqual(requested_models(opts),["rmvp_mlm"])
        with tempfile.TemporaryDirectory() as root:
            folder=Path(root)
            prefix=folder/"geno"
            prefix.with_suffix(".bim").write_text("2 a 0 200 C G\n2 b 0 300 T A\n2 c 0 301 T C\n")
            panel=Panel(prefix,5,3)
            scan=Scan(np.array([.05,1e-10,1e-13]),None,None,2)
            qtls=[dict(QTL_ID="q",CHR=2,Start=170,End=300)]
            ev=SimpleNamespace(known=[dict(Trait="Nova",QTL_ID="q",MSUID="g",Known_Symbol="one;alias",CHR=2)],
                               candidates=[])
            batch=SimpleNamespace(scans={"Nova":{"rmvp_mlm":dict(Lambda_GC=1.,Lambda_Gate="PASS")}})
            tr=catalog_track("Nova",batch,opts,ev,qtls,panel,scan,folder)
            self.assertEqual(tr.peaks[0]["SNP"],"b")
            single(tr,dict(bonf_p=1e-7,p_eff=1e-6),Atlas(opts,[],{}),folder)
            art=next(folder.rglob("*.svg")).read_text()
            self.assertIn("alias",art)
            self.assertIn("Catalog overlap",art)
            self.assertNotIn("Tier 1 consensus",art)

    def test_selected_supplements_follow_ld_manifest_and_avoid_orphan_files(self):
        from types import SimpleNamespace
        from workflow.scripts.stage15.supplement_files import collect
        from PIL import Image
        with tempfile.TemporaryDirectory() as root:
            d=Path(root)
            source=d/"out"
            qq=source/"Stage04_SingleLocus_LMM/figures"
            ld=source/"Nova/Stage09_FineMapping_Audit/ldblock"
            ld.mkdir(parents=True)
            qq.mkdir(parents=True)
            Image.new("RGB",(10,10)).save(qq/"rmvp_mlm.Nova_qq.png")
            (ld/"q.w1.pdf").write_bytes(b"%PDF-1.4\ntest\n%%EOF\n")
            (ld/"foreign.pdf").write_bytes(b"%PDF-1.4\nstale")
            (ld/"ldblock_manifest.tsv").write_text("window\tQTL_ID\tregion\tstatus\tpdf_path\n"
                "q.w1\tq\tChr1:1-50\tOK\t/external/q.w1.pdf\nq.w2\tq\tChr1:60-99\tINSUFFICIENT_SNPS\tNA\n")
            batch=SimpleNamespace(out=source,base=lambda t:source/t,cfg={"models":{"ldblockshow":True}},
                                  scans={"Nova":{"rmvp_mlm":{}}})
            collect(batch, ["Nova"], d/"support")
            self.assertEqual([p.name for p in (d/"support").rglob("*.pdf")],["q.w1.pdf"])
            self.assertEqual(len(list((d/"support").rglob("*.png"))),1)
            self.assertIn("INSUFFICIENT_SNPS",(d/"support"/"Sources.tsv").read_text())
            with self.assertRaises(FileExistsError):
                collect(batch, ["Nova"], d/"support")
            (ld/"q.w1.pdf").write_bytes(b"%PDF-1.4\ncut")
            with self.assertRaises(ValueError):
                collect(batch, ["Nova"], d/"another")

    def test_paper_panels_allow_genes_outside_ranked_regions_and_keep_missing_genotypes(self):
        from workflow.scripts.stage15.panels import detail_targets, gene_gaps, material_calls
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.genome import Panel
        from types import SimpleNamespace
        import pandas as pd
        import numpy as np
        with tempfile.TemporaryDirectory() as root:
            prefix=Path(root)/"geno"
            prefix.with_suffix(".bim").write_text("2 a 0 200 C G\n2 b 0 300 T A\n2 c 0 400 T C\n")
            gff=Path(root)/"genes.gff3"
            gff.write_text("Chr2\t.\tgene\t190\t210\t.\t+\t.\tID=X\nChr2\t.\tgene\t220\t240\t.\t-\t.\tID=Y\n")
            panel=Panel(prefix,3,3)
            opts=choices(dict(plots="panels",detail_genes="X,Y"),["Fresh"],["gemma_lmm","rmvp_mlm"])
            targets,models=detail_targets(panel,opts,[],gff)
            self.assertEqual(list(targets),["a"])
            gaps=gene_gaps(list(models.values()))
            self.assertEqual(gaps[0]["Intergenic_BP"],9)
            opts.detail_genes=["NoSuchGene"]
            with self.assertRaises(ValueError):
                detail_targets(panel,opts,[],gff)
            sample=pd.DataFrame({"Taxa":["001","p2","p3"],"Name":["01","02","03"]}).set_index("Taxa")
            traits=pd.DataFrame({"Fresh":[1,np.nan,3]},index=sample.index)
            frame=material_calls(sample,traits,panel,{"a":np.array([1.,0.,np.nan])})
            self.assertEqual(frame["GT:a"].tolist(),["C/G","G/G","NA"])
            self.assertEqual(frame.loc["p3","Trait:Fresh"],3)

    def test_marker_groups_keep_the_actual_alleles_including_heterozygotes(self):
        from workflow.scripts.stage15.combinations import haplotype_counts
        import pandas as pd
        df = pd.DataFrame({"GT:a":["C/C","A/C","C/C","NA"],"GT:b":["A/A","T/T","A/A","T/T"],
                           "Trait:Test":[1.,2.,3.,4.]})
        rows=haplotype_counts(df, ["a","b"], ["Test"])
        first=next(r for r in rows if r["Genotypes"]=="C/C | A/A")
        self.assertEqual((first["Called"],first["N_Trait"],first["Mean"]),(2,2,2.))
        self.assertEqual(sum(r["Called"] for r in rows),3)

    def test_details_can_run_alone_and_have_both_analyses(self):
        from workflow.scripts.stage15.render import requested_models
        from workflow.scripts.stage15.options import choices
        models = ["gemma_lmm","rmvp_mlm","emmax"]
        for raw in (dict(plots="gene",detail_genes="G"), dict(plots="panels")):
            self.assertEqual(requested_models(choices(raw, ["T"], models)),models[:2])

    def test_lod_only_regions_have_no_fabricated_minimum_p(self):
        from workflow.scripts.stage15.population import shared_regions
        a = dict(Trait="T",CHR=2,Start=1,End=50,Min_P="NA",Rep_SNP="a",Rep_BP=20)
        b = dict(a,Trait="U",Rep_SNP="b",Rep_BP=21)
        region, = shared_regions([a,b],str)
        self.assertEqual(region["Best_Min_P"],"NA")
        region, = shared_regions([a,dict(b,Min_P=".01")],str)
        self.assertEqual(region["Anchor_SNP"],"b")
