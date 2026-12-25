"""Exercise the file contracts of the statistical audit and publication scripts."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import openpyxl
import yaml

from workflow.scripts.downstream import integrate_known_genes_and_candidates as integration

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestDelivery(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.out = self.d / "output"
        self.out.mkdir()
        shutil.copytree(ROOT / "config", self.d / "config")
        self.cfg = self.d / "config/config.yaml"
        config = yaml.safe_load(self.cfg.read_text())
        self.traits = ["Height", "Height_BLUP"]
        config["random_seed"] = 77
        config["models"].update(fast3_qtn=True, mlmm=False)
        config["fast3"]["calibration"] = "original"
        config["finemapping"].update(solver="original", coverage=.9, susie_source_model="rmvp_mlm", input_mode="wald")
        config["traits"]["gwas_traits"] = self.traits
        config["consensus"]["study_wide_n_traits"] = len(self.traits)
        self.cfg.write_text(yaml.safe_dump(config))

    def call(self, script, *args):
        subprocess.run([sys.executable, SCRIPTS / script, *args], cwd=self.d,
                       stdout=subprocess.PIPE, check=True)

    def test_heritability_disagreement_preserves_audited_source(self):
        audit = dict(heritability_by_trait={"t": .6}, phenotype_qc_by_trait={
            "t": {"H2_status": "LEGACY_UNVERIFIED", "n_valid": 200}})
        summary = integration.phenotype_summary(audit, "t", "0.91")
        self.assertEqual(summary["H2_Comparison"], "MISMATCH")
        self.assertEqual(summary["广义遗传力H2"], .6)
        self.assertEqual(summary["N_Pheno"], 200)

    def test_gene_evidence_stays_with_its_qtl(self):
        d = self.d
        (d / "windows").write_text("name\tQTL_ID\tchrom\tstart\tend\n"
                                   "w1\ta\t1\t100\t200\nw2\tb\t1\t180\t320\n")
        (d / "genes").write_text("Chr1\t.\tgene\t182\t199\t.\t+\t.\tID=G\n")
        (d / "susie_summary.json").write_text(json.dumps([
            dict(window="w1", status="OK", converged=True),
            dict(window="w2", status="NOT_CONVERGED", converged=False)]))
        (d / "pip").write_text("window\tQTL_ID\tCHR\tPOS\tPIP\tcs_id\tconverged\n"
                               "w1\ta\t1\t198\t0.00134256\tCS1\tYes\nw2\tb\t1\t198\t0.9\tCS1\tYes\n")
        (d / "ricepilaf_top_genes.tsv").write_text("name\tQTL_ID\trank\tGene\tcombined_score\n")
        self.call("stage11/gene_triangulation.py", "--config", self.cfg, "--windows-tsv", "windows",
                  "--gff3", "genes", "--susie-pips", "pip", "--magma-fdr", "empty",
                  "--ann-vcf", "empty", "--gwas-mlm", "empty", "--ricepilaf-dir", ".",
                  "--out-all", "all", "--out-top", "top")
        a, b = table(d / "top")
        self.assertEqual((a["Dim1"], b["Dim1"], b["Max_PIP"]), ("1", "0", "NA"))
        self.assertEqual((a["In_CS"], a["CS_Coverage"]), ("Yes", "0.9"))
        self.assertEqual(a["Max_PIP"], "0.00134256")
        self.assertEqual(a["Next_Same_Score_Gene"], "NA")
        self.assertNotIn("In_95CS", a)
        self.assertEqual(a["MAGMA_FDR"], "NA")
        self.assertEqual((a["Func_Var_MLM_P"], a["Func_Var_Status"]), ("NA", "NO_VARIANTS"))

    def test_same_score_at_candidate_cutoff_is_visible_without_adding_tests(self):
        from workflow.scripts.stage11.gene_triangulation import select_candidates
        def gene(name, qtl="q", score=1, te="No", conv="Yes"):
            return dict(Gene_ID=name, QTL_ID=qtl, Evidence_Dimensions_Met=score, Is_TE=te,
                        SuSiE_Converged=conv, Max_PIP=0.00132431)

        rows = [gene("A"), gene("B"), gene("TE", te="Yes"), gene("C"), gene("D"),
                gene("E","r"), gene("F","r"), gene("G","r",0),
                gene("H","s"), gene("I","s"), gene("J","s",conv="No")]
        picks = select_candidates(rows, 2)
        self.assertEqual([r["Gene_ID"] for r in picks], list("ABEFHI"))
        self.assertEqual(picks[1]["Next_Same_Score_Gene"], "C")
        self.assertEqual(picks[1]["Next_Same_Score_PIP"], "0.00132431")
        self.assertNotIn("Next_Same_Score_Gene", picks[3])
        self.assertEqual(picks[-1]["Next_Same_Score_PIP"], "NA")

    def test_gene_input_rejects_cross_mode_or_truncated_pips(self):
        import hashlib
        from workflow.scripts.stage11.gene_triangulation import read_susie
        summary = self.d / "susie_summary.json"
        row = dict(window="w", QTL_ID="q", status="OK", converged=True, n_snps=2,
                   input_mode="matched", phenotype_file="trait.Height.txt")
        pips = self.d / "pips.tsv"
        header = "window\tQTL_ID\tSNP\tPIP\tPOS\tcs_id\tconverged\tSuSiE_Input\n"
        first = "w\tq\ta\t0.8\t1\tCS1\tYes\tmatched\n"
        second = "w\tq\tb\t0.1\t2\t\tYes\tmatched\n"
        local = "".join(line.split("\t", 2)[2] for line in (header, first, second))
        row.update(source_batch="study", pip_sha256=hashlib.sha256(local.encode()).hexdigest())
        summary.write_text(json.dumps([row]))

        def load():
            source = {"SuSiE_Input": "matched", "Source_Trait": "Height", "Source_Batch": "study"}
            return read_susie(pips, {"w": "q"}, source)

        pips.write_text(header + first + second)
        self.assertEqual(len(load()[1]["q"]), 2)
        for bad in [header, header + first, header + first*2, header + first + second.replace("matched", "wald"),
                    header + first + second.replace("0.1", "0.99"), header + second + first]:
            pips.write_text(bad)
            with self.assertRaises(ValueError):
                load()
        pips.write_text(header + first + second)
        for other in [dict(row, input_mode="wald"), dict(row, phenotype_file="trait.Other.txt"),
                      dict(row, source_batch="old")]:
            summary.write_text(json.dumps([other]))
            with self.assertRaises(ValueError):
                load()

    def test_functional_variant_p_one_and_missing_are_distinct(self):
        d = self.d
        (d / "windows").write_text("name\tQTL_ID\tchrom\tstart\tend\nw\tq\t1\t1\t500\n")
        (d / "genes").write_text("".join(
            f"Chr1\t.\tgene\t{i}\t{i+10}\t.\t+\t.\tID=G{i}\n" for i in (10, 30, 50)))
        (d / "susie_summary.json").write_text('[{"window":"w","status":"NO_DATA"}]')
        (d / "pip").write_text("window\tQTL_ID\tPIP\n")
        (d / "ricepilaf_top_genes.tsv").write_text("name\tQTL_ID\trank\tGene\tcombined_score\n")
        (d / "ann").write_text("".join(
            f"Chr1\t{i}\ts{i}\tA\tT\t.\t.\tANN=T|missense|MODERATE|g|G{gene}\n"
            for i, gene in [(10,10), (30,30), (50,50), (51,50)]))
        def run(values, workers="1"):
            (d / "mlm").write_text("SNP\tP\n" + values)
            self.call("stage11/gene_triangulation.py", "--config", self.cfg, "--windows-tsv", "windows",
                      "--gff3", "genes", "--susie-pips", "pip", "--magma-fdr", "fdr",
                      "--ann-vcf", "ann", "--gwas-mlm", "mlm", "--ricepilaf-dir", ".", "--workers", workers,
                      "--out-all", "all", "--out-top", "top")
        (d / "fdr").write_text("GENE\tP\tBH_FDR\nG10\t0.0009999999\t0.049999999\n")
        run("s10\t1\ns50\t0.002\ns51\tNA\n")
        before = [(d / f).read_bytes() for f in ("all", "top")]
        run("s10\t1\ns50\t0.002\ns51\tNA\n", workers="4")
        self.assertEqual(before, [(d / f).read_bytes() for f in ("all", "top")])
        gene = next(r for r in table(d / "top") if r["Gene_ID"] == "G10")
        self.assertEqual((float(gene["MAGMA_P"]), float(gene["MAGMA_FDR"])), (.0009999999, .049999999))
        self.assertEqual((gene["MAGMA_FDR_Sig"], gene["Dim2_Strict_FDR"]), ("Yes", "1"))
        rows = {r["Gene_ID"]: (r["Func_Var_MLM_P"], r["N_Func_P"], r["Func_Var_Status"], r["Dim3"])
                for r in table(d / "top")}
        self.assertEqual(rows["G10"], ("1.0000e+00", "1", "OK", "0"))
        self.assertEqual(rows["G30"], ("NA", "0", "NO_VALID_P", "0"))
        self.assertEqual(rows["G50"], ("2.0000e-03", "1", "PARTIAL", "1"))
        with self.assertRaises(subprocess.CalledProcessError):
            run("s10\t1.2\n")

    def test_fdr_does_not_reward_invalid_tests(self):
        rows = {i: dict(QK_Net_Contrast_P=p, Hap_Test_Status=status) for i, (p, status) in
                enumerate([(0.04, "OK"), (0.8, "OK"), (1e-20, "PARTIAL_ALIAS")])}
        self.assertEqual(integration.global_haplotype_fdr(rows), {0: .08, 1: .8})
        self.assertEqual(integration.priority_class(False, .04, .08, 2, 1), "Novel_Strong_TierB")
        self.assertEqual(integration.priority_class(False, .01, .02, 2, 1), "Novel_Star_TierA")
        self.assertEqual(integration.priority_class(False, .01, None, 2, 1), "Novel_Strong_TierB")

    def test_fast3_diagnostics_cannot_be_published_as_hits(self):
        from argparse import Namespace
        from workflow.scripts.stage12.finalize_master_and_manifest import model_diagnostics
        from workflow.scripts.stage12.write_final_report import fit_summary
        switches = dict(fast3_qtn=True, blupmrllm=False, remmax=False)
        p = self.d / "fast3.json"
        args = Namespace(fast3_audit=p, blup_audit="", remmax_audit="")
        for reason in ("HE_FALLBACK", "H2_DEFAULTED", "GAMMA_NONFINITE"):
            record = dict(model="fast3_qtn", fit_notes=[reason], n_sig=1, result_status="TABLE")
            p.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "diagnostic-only"):
                model_diagnostics(args, switches)
            record.update(n_sig=0, n_withheld_lod=3, evidence="ELIGIBLE")
            p.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "evidence"):
                model_diagnostics(args, switches)
            record["evidence"] = "DIAGNOSTIC_ONLY"
            p.write_text(json.dumps(record))
            report = "".join(fit_summary(model_diagnostics(args, switches)))
            self.assertIn(reason, report)
            self.assertIn("仅供诊断", report)

    def test_phenotype_and_interval_counts_match_panel_even_for_empty_delivery(self):
        from workflow.scripts.stage12.delivery import validate_counts
        for n, rows in [(49, []), (999, []), (99, [{"N_Pheno": "100"}]), (100, [{"N_Pheno": "100", "N_Called_Pheno": "101"}])]:
            ph = {"phenotype_qc_by_trait": {"Height": {"n_valid": n}}}
            with self.assertRaises(ValueError):
                validate_counts({"n_samples": 100}, ph, "Height", rows, {})
        ph = {"phenotype_qc_by_trait": {"Height": {"n_valid": 100}}}
        validate_counts({"n_samples": 100}, ph, "Height", [], {})
        with self.assertRaises(ValueError):
            validate_counts({"n_samples": 100}, ph, "Height", [], {"gemma_lmm": {"N_Analyzed": 80}})

    def test_susie_warnings_depend_on_scale_fit_and_method(self):
        from workflow.scripts.stage12.delivery import finemapping_counts, window_notes
        meta = dict(status="OK", converged=True, n_snps=10, z_ld_ratio=1.000000001, sigmasq=1., tausq=0.,
                    solver_warnings=[])
        mle = dict(method="MLE", meansq=2.)
        self.assertEqual(window_notes(meta, mle), [])
        warn = dict(meta, z_ld_ratio=1.5, sigmasq=.4, tausq=.24)
        self.assertEqual(window_notes(warn, mle), ["Z_LD_MISMATCH", "SIGMA_FLOOR", "TAU_CEILING"])
        self.assertEqual(window_notes(warn, dict(mle, method="moments")), ["Z_LD_MISMATCH"])
        self.assertEqual(window_notes(dict(meta, sigmasq=2.4), mle), ["SIGMA_CEILING"])
        self.assertEqual(window_notes(dict(meta, tausq=None), mle), ["VARIANCE_UNAVAILABLE"])
        self.assertEqual(window_notes(dict(meta, solver_warnings=["WARNING: update"]), mle), ["SOLVER_WARNING"])
        with self.assertRaises(ValueError):
            window_notes(dict(meta, solver_warnings="none"), mle)
        failed = dict(warn, status="NOT_CONVERGED", converged=False)
        self.assertIn("NOT_CONVERGED", window_notes(failed, mle))
        for status, count in (("EMPTY_REGION", 0), ("TOO_FEW_SNPS", 1)):
            self.assertEqual(window_notes(dict(status=status, converged=False, n_snps=count), mle), [status])
        for bad in [dict(meta, converged=False), dict(meta, status="FAILED"), dict(meta, n_snps=1),
                    dict(meta, n_snps=True), dict(meta, z_ld_ratio=None), dict(meta, z_ld_ratio=True),
                    dict(meta, z_ld_ratio=-1.), dict(meta, z_ld_ratio=float("nan"))]:
            with self.assertRaises(ValueError):
                window_notes(bad, mle)
        self.assertEqual(finemapping_counts([])["SuSiE_Notes"], "NO_WINDOWS")
        counts = finemapping_counts([dict(status=x["status"], notes=window_notes(x, mle))
                                    for x in (meta, warn, failed)])
        self.assertEqual([counts[k] for k in ("SuSiE_Windows", "SuSiE_Converged", "SuSiE_Z_LD_Warnings",
                                              "SuSiE_Variance_Bounds")], [3, 2, 2, 2])

    def test_susie_windows_match_trait_coordinates_and_eligible_intervals(self):
        from workflow.scripts.stage12.delivery import read_finemapping
        from workflow.scripts.stage12.write_final_report import finemapping_report
        windows, summary = self.d / "windows", self.d / "summary.json"
        qtls = [dict(QTL_ID="q", CHR="1", Start="2", End="8", Evidence_Tier="Tier 1")]
        header = "name\tQTL_ID\tchrom\tstart\tend\n"
        windows.write_text(header)
        summary.write_text("[]")

        def read(rows):
            settings = dict(meansq=1., method="MLE", input_mode="matched")
            return read_finemapping(windows, summary, "Height", 80, settings, rows)

        self.assertEqual(read([]), [])
        self.assertIn("无待分析窗口", finemapping_report([]))
        with self.assertRaises(ValueError):
            read(qtls)
        windows.write_text(header + "a\tq\t1\t2\t5\nb\tq\t1\t6\t8\n")
        a = dict(window="a", QTL_ID="q", chrom=1, start_bp=2, end_bp=5, n_samples=80,
                 phenotype_file="trait.Height.txt", status="OK", n_snps=12, converged=True,
                 z_ld_ratio=.8, sigmasq=1., tausq=1.e-12, solver_warnings=[],
                 input_mode="matched", null_vg_over_ve=2., n_covariates=5)
        b = dict(a, window="b", start_bp=6, end_bp=8)
        summary.write_text(json.dumps([a, b]))
        self.assertEqual(len(read(qtls)), 2)
        self.assertIn("未触发", finemapping_report(read(qtls)))
        with self.assertRaises(ValueError):
            read([dict(qtls[0], Evidence_Tier="Tier 3")])
        for wrong in [[], {}, [a], [b, a], [a, a], [a, dict(b, start_bp=5)], [a, dict(b, n_samples=79)],
                      [a, dict(b, phenotype_file="trait.Other.txt")], [a, dict(b, QTL_ID="r")],
                      [a, dict(b, input_mode="wald")], [a, dict(b, null_vg_over_ve=1.)],
                      [a, dict(b, z_ld_ratio=3.)],
                      [a, {k: v for k, v in b.items() if k != "z_ld_ratio"}]]:
            summary.write_text(json.dumps(wrong))
            with self.assertRaises(ValueError):
                read(qtls)
        windows.write_text(header + "a\tq\t1\t2\t5\na\tq\t1\t2\t5\n")
        summary.write_text(json.dumps([a, a]))
        with self.assertRaises(ValueError):
            read(qtls)

    def test_consensus_to_supplement(self):
        d, out = self.d, self.out
        qc = out / "Stage01_GenotypeQC/qc_metrics.json"
        qc.parent.mkdir()
        qc.write_text(json.dumps(dict(n_samples=100, n_snps_M=1000000, m_eff=500000,
            variant_max_missing_geno=.25, random_seed=2026, panel30k_snps=30000, panel_hd_snps=200000, bonf_alpha=.05,
            bonf_p=5e-8, p_eff=1e-7, sugg_p=1e-6)))
        (d / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\nx\t10\t0\t0.1\n")
        (d / "geno.bim").write_text("1 x 0 200000 A T\n")
        (d / "geno.fam").write_text("".join(f"0 I{i} 0 0 0 -9\n" for i in range(100)))
        (d / "geno.bed").write_bytes(b"\x6c\x1b\x01" + bytes(2) + b"\xf0" + b"\xff"*22)
        (d / "phe").write_text(f"Taxa\t{self.traits[0]}\n" + "".join(f"I{i}\t{i}\n" for i in range(100)))
        hdr = "SNP\tCHR\tBP\tP\tMODEL\tSTAT\n"
        for key, model in (("a", "gemma_lmm"), ("b", "blink")):
            (d / key).write_text(hdr + f"x\t1\t200000\t1e-10\t{model}\t6\n")
        (d / "pairs").write_text("SNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tP\tBH_FDR_FullSet\t"
                                  "SIG_BONF\tSIG_BH_FDR\tEXPLORATORY_1E8\tVARIANCE_FIT\n")
        (d / "remmax.json").write_text(json.dumps(dict(model="remmax_aa", variance_fit="NOT_CONVERGED",
                                                       n_prefiltered_pairs=0)))
        (d / "fast3.json").write_text(json.dumps(dict(model="fast3_qtn", result_status="NO_QTN", n_sig=0,
                                                       evidence="ELIGIBLE", n_withheld_lod=0,
                                                       fit_notes=["GAMMA_ITERATION_LIMIT", "GAMMA_CV_NONFINITE"])))
        (d / "blup.json").write_text(json.dumps(dict(model="blupmrllm", variance_fit="CONVERGED")))
        self.call("stage08/build_qtl_consensus.py", "--config", self.cfg, "--qc-json", qc,
                  "--remmax", "pairs", "--remmax-audit", "remmax.json",
                  "--pheno-tsv", "phe", "--trait", self.traits[0], "--out-hit-qc", "hits",
                  "--var-stats", "stats", "--bfile", "geno", "--camp-a-sigs", "a",
                  "--camp-b-sigs", "b", "--out-master", "master", "--out-windows", "win",
                  "--out-bed", "intervals", "--out-epi-pairs", "epi", "--out-env-peaks", "env")
        qid = table(d / "master")[0]["QTL_ID"]
        (d / "ph").write_text(json.dumps({
            "heritability_by_trait": {t: 0.6 for t in self.traits},
            "phenotype_qc_by_trait": {t: {"n_valid": 100, "H2_status": "LEGACY_UNVERIFIED"}
                                      for t in self.traits}}))
        (d / "lambda").write_text(
            "Trait\tModel\tCount_Match\tLambda_Gate(0.85-1.15)\tLambda_GC\tN_SNPs_Tested\t"
            "Expected_M\tExpected_Tested_M\tN_Raw\tN_Invalid\n" +
            "".join(f"{t}\t{model}\tPASS\tPASS\t1.01\t1000000\t1000000\t1000000\t1000000\t0\n"
                    for t in self.traits for model in ("rmvp_mlm", "emmax", "emmax_cov")) +
            "".join(f"{t}\tgemma_lmm\tWARN_COUNT\tWARN_LAMBDA\t1.34\t999985\t1000000\t999990\t999990\t5\n"
                    for t in self.traits))
        (out / "Stage04_SingleLocus_LMM").mkdir()
        shutil.copy(d / "lambda", out / "Stage04_SingleLocus_LMM/gwas_lambda_qc.tsv")
        (d / "strat").write_text("QTL_ID\tGene_ID\tSubpop_Stratum\n")
        (d / "cc").write_text("CompleteCase_Status\n")
        (d / "cond").write_text("Status\nFAILED_GEMMA\n")
        (d / "genes").write_text("QTL_ID\tGene_ID\tKnown_Symbol\tEvidence_Dimensions_Met\tMax_PIP\tN_High_Mod\tCHR\tStart\tEnd\tIn_CS\tCS_Coverage\tNext_Same_Score_Gene\tNext_Same_Score_PIP\n"
                                 f"{qid}\tG\t-\t2\t0.5\t1\t1\t190000\t210000\tYes\t0.9\tCUTGENE\t0.499\n")
        (d / "ties.tsv").write_text("name\tQTL_ID\tinterval\trank\tGene\tcombined_score\tCutoff\tSelected\n"
                                    f"w\t{qid}\tChr01:1-400000\t3\tG3\t7\t3\tYes\n"
                                    f"w\t{qid}\tChr01:1-400000\t4\tG4\t7\t3\tNo\n")
        for t in self.traits:
            base = out / "traits" / t / "no_bpea"
            s12 = base / "Stage12_Final_Delivery"
            windows = base / "Stage08_Consensus/tier12_windows.tsv"
            windows.parent.mkdir(parents=True)
            shutil.copy(d / "win", windows)
            susie = base / "Stage09_FineMapping_Audit/susie_inf/susie_summary.json"
            susie.parent.mkdir(parents=True)
            susie.write_text(json.dumps([
                dict(window=w["name"], QTL_ID=w["QTL_ID"], chrom=int(w["chrom"]), start_bp=int(w["start"]),
                     end_bp=int(w["end"]), phenotype_file=f"trait.{t}.txt", n_samples=100, n_snps=20,
                     status="OK", converged=True, sigmasq=.2, tausq=.06, z_ld_ratio=3.5,
                     solver_warnings=["WARNING: update"], input_mode="wald")
                for w in table(windows)]))
            con = base / "Stage11_Gene_Haplotype_Valid/Top_Gene_Haplotype_Contrasts.tsv"
            con.parent.mkdir(parents=True)
            # Include an extra estimable anchor even though it is absent from the top genes.
            con.write_text("QTL_ID\tGene_ID\tHap_Test_Status\tQK_Net_Contrast_P\n"
                           f"{qid}\tG\tOK\t0.04\nAnchor\tother\tOK\t0.8\n")
            master = s12 / "Master_QTL_Consensus_with_Genes.tsv"
            (d / "blink.json").write_text(json.dumps(dict(model="blink", trait=t, n_panel=200000,
                n_invariant=0, invariant_snps=[], bonf_hd=.05/200000, n_reported=200000, n_valid=200000,
                n_sig=1, sig_snps=["x"], selection="Kansas")))
            self.call("stage12/finalize_master_and_manifest.py", "--config", self.cfg, "--blink-audit", "blink.json",
                      "--windows", windows, "--susie-summary", susie,
                      "--remmax-audit", "remmax.json", "--fast3-audit", "fast3.json",
                      "--blup-audit", "blup.json",
                      "--trait", t, "--downstream-tag", "no_bpea", "--use-bpea", "false", "--master-qtl",
                      "master", "--top-genes", "genes", "--strat-haps", "strat", "--qc-json", qc,
                      "--pheno-json", "ph", "--lambda-qc", "lambda", "--ricepilaf-ties", "ties.tsv",
                      "--out-master", master,
                      "--out-top", s12 / "Top_Candidate_Genes_Per_QTL.tsv", "--out-strat",
                      s12 / "Top_Gene_Haplotypes_Stratified.tsv", "--out-manifest", s12 / "run_manifest.json")
            report = s12 / "Final_Integrated_GWAS_Report.md"
            self.call("stage12/write_final_report.py", "--manifest", s12 / "run_manifest.json", "--master-qtl", master,
                      "--top-genes", "genes", "--depth-audit", "depth", "--complete-case", "cc",
                      "--cond-lmm", "cond", "--hap-contrasts", con, "--trait", t, "--out-md", report)
            self.assertIn("FAILED_GEMMA=1", report.read_text())
            for flag in ("Z_LD_MISMATCH", "SIGMA_FLOOR", "TAU_CEILING", "3.5", "候选排序", "SOLVER_WARNING"):
                self.assertIn(flag, report.read_text())
            self.assertIn("未收敛", report.read_text())
            self.assertIn("GAMMA_ITERATION_LIMIT", report.read_text())
            self.assertIn("GAMMA_CV_NONFINITE", report.read_text())
            self.assertIn("初筛 P 值", report.read_text())
            self.assertIn("G3", report.read_text())
            self.assertIn("G4", report.read_text())
            mf = json.loads((s12 / "run_manifest.json").read_text())
            self.assertEqual(mf["remmax_variance_fit"], "NOT_CONVERGED")
            self.assertEqual(mf["blup_variance_fit"], "CONVERGED")
            self.assertEqual(mf["fast3_fit_notes"], ["GAMMA_ITERATION_LIMIT", "GAMMA_CV_NONFINITE"])
            self.assertEqual(mf["pipeline_version"], "4.8.1")
            self.assertEqual(mf["fast3_result"], "NO_QTN")
            self.assertEqual(mf["single_locus_qc"]["gemma_lmm"]["N_Invalid"], 5)
            self.assertEqual(mf["n_top_genes"], 1)
            self.assertEqual(mf["finemapping_qc"][0]["z_ld_ratio"], 3.5)
            for value in ("WARN_COUNT", "WARN_LAMBDA", "999985", "1.34", "NO_QTN"):
                self.assertIn(value, report.read_text())
            self.assertEqual(mf["magma_source_model"], "gemma_lmm")
            self.assertEqual(mf["susie_source_model"], "rmvp_mlm")
            self.assertEqual(mf["susie_input"], "wald")
            self.assertIn("原始分型", report.read_text())
            self.assertIn("数值精度", report.read_text())
            self.assertIn("CUTGENE", report.read_text())
            self.assertIn("0.499", report.read_text())
            self.assertEqual(mf["susie_coverage"], .9)
            self.assertEqual(mf["random_seed"], 77)
            self.assertEqual(mf["qc_metrics"]["random_seed"], 2026)
            for value in ("90%", "MAGMA 使用 gemma_lmm", "批次随机种子为 `77`", "面板随机种子为 `2026`"):
                self.assertIn(value, report.read_text())
            self.assertIn("v4.8.1", report.read_text())
            self.assertIn("计划性状数为 2", report.read_text())
            self.assertNotIn("MAF >= 0.05", report.read_text())
            self.assertNotIn("bpea", mf["enabled_models"])
        master = out / "AllTraits_Master_QTL_Summary.no_bpea.tsv"
        self.call("stage12/aggregate_all_traits.py", "--traits-dir", out / "traits",
                  "--traits-csv", ",".join(self.traits), "--downstream-tag", "no_bpea",
                  "--out-qtl", master, "--out-summary", out / "AllTraits_Pipeline_Summary.no_bpea.tsv")
        parallel_master = out / "Check_Master_QTL_Summary.tsv"
        parallel_summary = out / "Check_Pipeline_Summary.tsv"
        self.call("stage12/aggregate_all_traits.py", "--traits-dir", out / "traits",
                  "--traits-csv", ",".join(self.traits), "--downstream-tag", "no_bpea",
                  "--out-qtl", parallel_master, "--out-summary", parallel_summary, "--workers", "2")
        self.assertEqual(master.read_bytes(), parallel_master.read_bytes())
        self.assertEqual((out / "AllTraits_Pipeline_Summary.no_bpea.tsv").read_bytes(), parallel_summary.read_bytes())
        for summary in table(out / "AllTraits_Pipeline_Summary.no_bpea.tsv"):
            self.assertEqual(summary["REMMAX_Fit"], "NOT_CONVERGED")
            self.assertEqual(summary["BLUPmrMLM_Fit"], "CONVERGED")
            self.assertEqual(summary["Fast3_Evidence"], "ELIGIBLE")
            self.assertEqual(summary["Fast3_Withheld_LOD"], "0")
            self.assertEqual(summary["Fast3_Notes"], "GAMMA_ITERATION_LIMIT,GAMMA_CV_NONFINITE")
            self.assertEqual(summary["RicePilaf_Tied_Windows"], "1")
            self.assertEqual(summary["SuSiE_Z_LD_Warnings"], "1")
            self.assertEqual(summary["SuSiE_Input"], "wald")
            self.assertEqual(summary["SuSiE_Variance_Bounds"], "1")
            self.assertIn("SIGMA_FLOOR", summary["SuSiE_Notes"])
            self.assertEqual(summary["gemma_lmm_N_Invalid"], "5")
            self.assertEqual(summary["gemma_lmm_Lambda_GC"], "1.34")
            self.assertIn("WARN_LAMBDA", summary["Single_Locus_Warnings"])
        # Mixing files from two batches or dropping an entire QTL must fail before writing.
        mf_path = s12 / "run_manifest.json"
        original = json.loads(mf_path.read_text())
        for field, bad in [("config_path", "/different"), ("study_wide_n_traits", 40),
                           ("finemapping_qc", []),
                           ("config_sha256", "3" * 64), ("effective_config_sha256", "8" * 64),
                           ("qtl_tier_counts", {"Tier 1": 5, "Tier 2": 0, "Tier 3": 0}),
                           ("n_top_genes", 0), ("enabled_models", []), ("single_locus_qc", {})]:
            mf_path.write_text(json.dumps(dict(original, **{field: bad})))
            result = subprocess.run([sys.executable, SCRIPTS / "stage12/aggregate_all_traits.py",
                "--traits-dir", out / "traits", "--traits-csv", ",".join(self.traits),
                "--downstream-tag", "no_bpea", "--out-qtl", out / "bad.tsv", "--out-summary", out / "bad2.tsv"],
                cwd=d, capture_output=True)
            self.assertNotEqual(result.returncode, 0, field)
            self.assertFalse((out / "bad.tsv").exists())
        mf_path.write_text(json.dumps(original))
        robust = out / "AllTraits_Tier_Robustness.no_bpea.tsv"
        self.call("stage14/audit_robustness.py", "--master-qtl", master, "--lambda-qc", "lambda",
                  "--out-tsv", robust)
        self.assertEqual(len(table(robust)), 2)
        wb = openpyxl.Workbook()
        wb.active.title = "汇总"
        wb.active.append(["Name"])
        wb.save(d / "test.xlsx")
        (d / "families.tsv").write_text("Trait\tFamily\nHeight\tA\nHeight_BLUP\tA\n")
        self.call("downstream/integrate_known_genes_and_candidates.py", "--pipeline-dir", d,
                  "--known-xlsx", "test.xlsx", "--trait-families", "families.tsv", "--workers", "2")
        integ = out / "Downstream_Integration/no_bpea"
        overview = table(integ / "00_Traits_Overview.tsv")
        self.assertEqual(overview[0]["广义遗传力H2"], "0.6")
        self.assertEqual(overview[0]["H2_status"], "LEGACY_UNVERIFIED")
        top = table(integ / "02_TopCandidates_Annotated_Full.tsv")
        self.assertEqual((top[0]["In_CS"], top[0]["CS_Coverage"]), ("Yes", "0.9"))
        self.assertEqual(top[0]["N_Hom_Minor_Pheno"], "10")
        self.assertEqual([float(r["QK_FDR_Global"]) for r in top], [.08, .08])
        self.assertTrue(all(r["Priority_Class"] == "Novel_Strong_TierB" for r in top))
        self.assertEqual(table(integ / "04_Pleiotropic_QTL_Hotspots.tsv")[0]["N_Trait_Families"], "1")
        pub = out / "Downstream_Integration/no_bpea"
        m2, m4 = pub / "shared_regions", pub / "pyramiding"
        m2.mkdir(parents=True)
        m4.mkdir()
        (m2 / "Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv").write_text("Hotspot_ID\nh\n")
        (m4 / "Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv").write_text("Trait\n")
        (m4 / "Top20_Elite_Breeding_Parents_Per_Trait.tsv").write_text("Trait\n")
        self.call("downstream/supplement.py", "--pipeline-dir", d, "--workers", "2")
        m6 = pub / "supplement"
        summary = (m6 / "Summary.md").read_text()
        self.assertIn("Tier 1 (n = 2)", summary)
        self.assertIn("r² ≥ 0.6", summary)
        book = openpyxl.load_workbook(next(m6.glob("*.xlsx")), read_only=True)
        self.assertEqual(len(book.sheetnames), 6)
        self.assertEqual(book.worksheets[2].max_row, 3)
        book.close()
        from workflow.scripts.downstream.supplement import verify_sensitivity
        stale = table(robust)
        stale[0]["Rep_SNP"] = "other"
        with self.assertRaisesRegex(ValueError, "Stale"):
            verify_sensitivity(out, "no_bpea", stale)
