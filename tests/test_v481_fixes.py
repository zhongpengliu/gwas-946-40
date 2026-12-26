"""Regression and integration tests for v4.8.1 fixes and portability hardening."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
import yaml

from reference_fixture import empty_ricepilaf, indexed_site
from gwas import ROOT, execute, initialize
from workflow.models import VERSION, V48_SOURCES, remmax_audit_summary, validate_models
from workflow.scripts.stage13.combine import shared_settings


class V481FixesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def _make_site_cfg(self, extra_models=None):
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text(encoding="utf-8"))
        indexed_site(cfg, self.root)
        cfg["models"].update(extra_models or {})
        cfg["runtime"]["host_python"] = sys.executable
        cfg["runtime"]["plot_python"] = sys.executable
        cfg["runtime"]["snakemake_bin"] = shutil.which("snakemake") or "snakemake"
        if shutil.which("plink"):
            cfg["runtime"]["host_plink"] = shutil.which("plink")
        return cfg

    def test_v481_models_accept_v480_archives(self):
        self.assertEqual(VERSION, "4.9.1")
        self.assertIn("4.8.1", V48_SOURCES)
        self.assertIn("4.8.0", V48_SOURCES)
        cfg = self._make_site_cfg()
        cfg["pipeline_version"] = "4.8.0"
        validate_models(cfg)

    def test_stage11_cross_window_evidence_attribution(self):
        """Overlapping windows preserve Covering_Windows and attribute PIP/CS to Evidence_Window."""
        # Build minimal Stage11 inputs reproducing both ZG_BLUP (w2 vs w3) and SC_BLUP (w1 conv vs w2 unconv).
        gff = self.root / "genes.gff3"
        gff.write_text(
            "Chr1\tMSU\tgene\t10000\t12000\t.\t+\t.\tID=LOC_Os01g00010;Note=kinase\n"
            "Chr1\tMSU\tgene\t50000\t52000\t.\t+\t.\tID=LOC_Os01g00020;Note=receptor\n"
            "Chr1\tMSU\tgene\t90000\t92000\t.\t+\t.\tID=LOC_Os01g00030;Note=only_unconv\n",
            encoding="utf-8",
        )
        windows = self.root / "windows.tsv"
        windows.write_text(
            "name\tQTL_ID\tchrom\tstart\tend\n"
            "QTL1_w2\tQTL1\t1\t5000\t15000\n"
            "QTL1_w3\tQTL1\t1\t8000\t20000\n"
            "QTL2_w1\tQTL2\t1\t45000\t55000\n"
            "QTL2_w2\tQTL2\t1\t48000\t95000\n",
            encoding="utf-8",
        )
        pips = self.root / "susie_all_pips.tsv"
        pip_rows = [
            "window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full",
            "QTL1_w2\tQTL1\tChr1__11000\t1\t11000\t0.5\t0.1\t5\t0.082867\tCS1\tYes\tA\tG\t5\tmatched\t0.082867",
            "QTL1_w3\tQTL1\tChr1__11000\t1\t11000\t0.5\t0.1\t5\t0.001874\t\tYes\tA\tG\t5\tmatched\t0.001874",
            "QTL2_w1\tQTL2\tChr1__51000\t1\t51000\t0.4\t0.1\t4\t0.017946\t\tYes\tA\tG\t4\tmatched\t0.017946",
        ]
        pips.write_text("\n".join(pip_rows) + "\n", encoding="utf-8")

        summary = [
            {"window": "QTL1_w2", "QTL_ID": "QTL1", "status": "OK", "converged": True, "n_snps": 1},
            {"window": "QTL1_w3", "QTL_ID": "QTL1", "status": "OK", "converged": True, "n_snps": 1},
            {"window": "QTL2_w1", "QTL_ID": "QTL2", "status": "OK", "converged": True, "n_snps": 1},
            {"window": "QTL2_w2", "QTL_ID": "QTL2", "status": "NOT_CONVERGED", "converged": False, "n_snps": 0},
        ]
        (self.root / "susie_summary.json").write_text(json.dumps(summary), encoding="utf-8")

        magma = self.root / "magma.tsv"
        magma.write_text("GENE\tP\tBH_FDR\n", encoding="utf-8")
        ann = self.root / "ann.vcf"
        ann.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
        gwas = self.root / "gwas.tsv"
        gwas.write_text("SNP\tCHR\tBP\tP\n", encoding="utf-8")
        rp_dir = self.root / "rp"
        rp_dir.mkdir()
        empty_ricepilaf(rp_dir, windows)
        cfg_p = self.root / "cfg.yaml"
        cfg_p.write_text(yaml.safe_dump(self._make_site_cfg()), encoding="utf-8")

        out_all = self.root / "all.tsv"
        out_top = self.root / "top.tsv"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage11/gene_triangulation.py"),
                "--config", str(cfg_p), "--windows-tsv", str(windows), "--gff3", str(gff),
                "--susie-pips", str(pips), "--magma-fdr", str(magma), "--ann-vcf", str(ann),
                "--gwas-mlm", str(gwas), "--ricepilaf-dir", str(rp_dir),
                "--out-all", str(out_all), "--out-top", str(out_top), "--workers", "1",
            ],
            check=True, capture_output=True, text=True,
        )
        with out_all.open(encoding="utf-8") as fh:
            rows = {r["Gene_ID"]: r for r in csv.DictReader(fh, delimiter="\t")}
        # 1) Converged w2 & w3 overlap -> Window & Evidence_Window both point to w2 (not overwritten by w3!)
        g1 = rows["LOC_Os01g00010"]
        self.assertEqual(g1["Window"], "QTL1_w2")
        self.assertEqual(g1["Evidence_Window"], "QTL1_w2")
        self.assertEqual(g1["Covering_Windows"], "QTL1_w2;QTL1_w3")
        self.assertEqual(g1["SuSiE_Window_Status"], "ALL_CONVERGED")
        self.assertEqual(g1["In_CS"], "Yes")
        self.assertEqual(g1["Dim1"], "1")
        # 2) Converged w1 & unconverged w2 -> Window points to converged w1, status flags PARTIAL_UNCONVERGED
        g2 = rows["LOC_Os01g00020"]
        self.assertEqual(g2["Window"], "QTL2_w1")
        self.assertEqual(g2["Evidence_Window"], "QTL2_w1")
        self.assertEqual(g2["Covering_Windows"], "QTL2_w1;QTL2_w2")
        self.assertEqual(g2["SuSiE_Converged"], "Yes")
        self.assertEqual(g2["SuSiE_Window_Status"], "PARTIAL_UNCONVERGED")
        # 3) Only unconverged w2 -> SuSiE_Converged=No, Evidence_Window=NA, Dim1=0
        g3 = rows["LOC_Os01g00030"]
        self.assertEqual(g3["Window"], "QTL2_w2")
        self.assertEqual(g3["Evidence_Window"], "NA")
        self.assertEqual(g3["SuSiE_Converged"], "No")
        self.assertEqual(g3["SuSiE_Window_Status"], "NOT_CONVERGED")
        self.assertEqual(g3["Dim1"], "0")

    def test_remmax_approx_count_hub_warning_and_stage08_strict_bonf(self):
        """REMMAX separates approx vs exact counts, flags hub inflation, and keeps BH out of strict REMMAX_Epi_Hit."""
        bim = self.root / "panel30k.bim"
        bim_lines = [f"6\tChr6__{10000 + i * 1000}\t0\t{10000 + i * 1000}\tA\tG\n" for i in range(40)]
        bim.write_text("".join(bim_lines), encoding="utf-8")
        # M_pairs = 40*39/2 = 780 -> bonf = 0.05/780 = 6.41e-5; P = 1e-4 passes BH (at rank 22: 22/780*0.05=1.41e-3) but FAILS Bonf!
        raw_approx = self.root / "epiAA"
        raw_approx.write_text("snp_0 snp_1 eff var chi p_app p\n" + "0 1 1 1 1 1e-6 0.01\n" * 120, encoding="utf-8")
        anno = self.root / "epiAA.anno"
        hdr = "snp_0 snp0_chr snp0_ID snp0_cm snp0_bp snp0_allele1 snp0_allele2 snp_1 snp1_chr snp1_ID snp1_cm snp1_bp snp1_allele1 snp1_allele2 eff var chi p_app p\n"
        anno_lines = [hdr]
        for i in range(1, 26):
            anno_lines.append(
                f"0 6 Chr6__10000 0 10000 A G {i} 6 Chr6__{10000 + i * 1000} 0 {10000 + i * 1000} A G 1.2 0.2 15.0 1e-6 1e-4\n"
            )
        anno.write_text("".join(anno_lines), encoding="utf-8")
        log = self.root / "fit.log"
        log.write_text("INFO:root:Variances converged.\n", encoding="utf-8")
        out_tsv = self.root / "epi_std.tsv"
        out_audit = self.root / "remmax_audit.json"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage06/standardize_remmax.py"),
                "--annotated", str(anno), "--raw-approx", str(raw_approx),
                "--bim-30k", str(bim), "--fit-log", str(log),
                "--out-tsv", str(out_tsv), "--out-audit", str(out_audit),
            ],
            check=True, capture_output=True, text=True,
        )
        audit = json.loads(out_audit.read_text(encoding="utf-8"))
        self.assertEqual(audit["n_approx_screened_pairs"], 120)
        self.assertEqual(audit["n_exact_lt_pcut_pairs"], 25)
        self.assertEqual(audit["n_prefiltered_pairs"], 25)
        self.assertEqual(audit["n_sig_bonf"], 0)
        self.assertEqual(audit["n_sig_bh_fdr"], 25)
        self.assertEqual(audit["top_hub_snp"], "Chr6__10000")
        self.assertEqual(audit["top_hub_snp_share"], 1.0)
        self.assertTrue(audit["hub_inflation_warning"])
        summary = remmax_audit_summary(out_audit)
        self.assertTrue(summary["hub_inflation_warning"])
        self.assertEqual(summary["n_approx_screened_pairs"], 120)

    @unittest.skipUnless(shutil.which("plink"), "PLINK required")
    def test_stage08_bh_only_not_strict_and_samechr_ld_clusters(self):
        """Stage08: BH-only REMMAX sets REMMAX_BH_Exploratory=Yes & REMMAX_Epi_Hit=No; distant r2=1 QTLs share SameChr_LD_Cluster."""
        ped = self.root / "geno.ped"
        mp = self.root / "geno.map"
        # 3 SNPs on Chr7: s1 at 1Mb & s2 at 4Mb have identical genotypes (r2=1), s3 at 8Mb is orthogonal (r2=0)
        mp.write_text("7 s1 0 1000000\n7 s2 0 4000000\n7 s3 0 8000000\n", encoding="utf-8")
        ped_rows = []
        pheno_rows = []
        for i in range(60):
            g12 = "A A" if i < 30 else "G G"
            g3 = "C C" if (i % 2 == 0) else "T T"
            ped_rows.append(f"S{i} S{i} 0 0 1 -9 {g12} {g12} {g3}\n")
            pheno_rows.append(f"S{i}\t{float(i)}\n")
        ped.write_text("".join(ped_rows), encoding="utf-8")
        bfile = self.root / "geno"
        subprocess.run([shutil.which("plink"), "--file", str(bfile), "--make-bed", "--out", str(bfile)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        phe = self.root / "traits.clean.tsv"
        phe.write_text("Taxa\tT1\n" + "".join(pheno_rows), encoding="utf-8")
        vstats = self.root / "vstats.tsv"
        vstats.write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\ns1\t30\t0.0\t0.5\ns2\t30\t0.0\t0.5\ns3\t30\t0.0\t0.5\n", encoding="utf-8")
        qc = self.root / "qc.json"
        qc.write_text(json.dumps({"bonf_p": 1e-7, "p_eff": 1e-6, "sugg_p": 2e-6, "n_snps_M": 500000, "m_eff": 50000}), encoding="utf-8")
        sig = self.root / "gemma.sig.tsv"
        sig.write_text("SNP\tCHR\tBP\tP\tSTAT\tMODEL\ns1\t7\t1000000\t1e-10\t10.0\tgemma_lmm\ns2\t7\t4000000\t1e-10\t10.0\tgemma_lmm\ns3\t7\t8000000\t1e-10\t10.0\tgemma_lmm\n", encoding="utf-8")
        rem = self.root / "remmax.tsv"
        rem.write_text(
            "SNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tP\tBH_FDR_FullSet\tSIG_BONF\tSIG_BH_FDR\tEXPLORATORY_1E8\tVARIANCE_FIT\n"
            "s1\t7\t1000000\ts3\t7\t8000000\t1e-5\t0.001\tNo\tYes\tNo\tCONVERGED\n",
            encoding="utf-8",
        )
        rem_audit = self.root / "remmax_audit.json"
        rem_audit.write_text(json.dumps({"model": "remmax_aa", "variance_fit": "CONVERGED", "n_prefiltered_pairs": 1, "n_exact_lt_pcut_pairs": 1}), encoding="utf-8")
        cfg_p = self.root / "cfg.yaml"
        cfg = self._make_site_cfg({"remmax": True, "blink": False, "mlmm": False, "fast3_qtn": False, "blupmrllm": False})
        cfg["traits"]["gwas_traits"] = ["T1"]
        cfg_p.write_text(yaml.safe_dump(cfg), encoding="utf-8")
        master = self.root / "master.tsv"
        epi = self.root / "epi.tsv"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage08/build_qtl_consensus.py"),
                "--config", str(cfg_p), "--qc-json", str(qc), "--var-stats", str(vstats),
                "--bfile", str(bfile), "--pheno-tsv", str(phe), "--out-hit-qc", str(self.root / "hit_qc.tsv"), "--trait", "T1",
                "--camp-a-sigs", str(sig), "--remmax", str(rem), "--remmax-audit", str(rem_audit),
                "--out-master", str(master), "--out-windows", str(self.root / "win.tsv"),
                "--out-bed", str(self.root / "intervals.bed"), "--out-epi-pairs", str(epi),
                "--out-env-peaks", str(self.root / "env.tsv"),
            ],
            check=True, capture_output=True, text=True,
        )
        with master.open(encoding="utf-8") as fh:
            rows = {r["Rep_SNP"]: r for r in csv.DictReader(fh, delimiter="\t")}
        # BH-only REMMAX must NOT mark strict REMMAX_Epi_Hit=Yes; must mark REMMAX_BH_Exploratory=Yes
        self.assertEqual(rows["s1"]["REMMAX_Epi_Hit"], "No")
        self.assertEqual(rows["s1"]["REMMAX_BH_Exploratory"], "Yes")
        self.assertEqual(len(epi.read_text(encoding="utf-8").splitlines()), 1)
        # SameChr LD clusters: s1 and s2 share cluster of size 2; s3 is singleton of size 1
        self.assertEqual(rows["s1"]["SameChr_LD_Cluster"], rows["s2"]["SameChr_LD_Cluster"])
        self.assertEqual(rows["s1"]["SameChr_LD_Cluster_Size"], "2")
        self.assertNotEqual(rows["s1"]["SameChr_LD_Cluster"], rows["s3"]["SameChr_LD_Cluster"])
        self.assertEqual(rows["s3"]["SameChr_LD_Cluster_Size"], "1")

    def test_stage15_direction_safety_init_trait_meta_and_panel_defaults(self):
        """init --trait-meta freezes metadata; panel_defaults supports panel_*; Composite_Score excludes undeclared traits."""
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.command import panel_defaults
        from workflow.scripts.stage15.materials import summarize_materials
        from workflow.scripts.stage15.options import choices

        # 1) panel_defaults supports panel_rice946 while rejecting arbitrary names like demo
        ref = self.root / "ref"
        (ref / "annotation").mkdir(parents=True)
        samples_tsv = ref / "annotation/samples.tsv"
        samples_tsv.write_text("Taxa\tName\tSubspecies\nS1\tA\tIndica\n", encoding="utf-8")
        self.assertEqual(panel_defaults({"panel_dir": str(ref / "panel_rice946")}), {"sample_info": samples_tsv})
        self.assertEqual(panel_defaults({"panel_dir": str(ref / "demo")}), {})

        # 2) gwas.py init --trait-meta freezes trait_meta.tsv and shared_settings excludes it
        phe = self.root / "traits.tsv"
        phe.write_text("ID\tLesion\tYield\n" + "".join(f"S{i}\t{i}\t{100-i}\n" for i in range(60)), encoding="utf-8")
        tmeta = self.root / "trait_meta.tsv"
        tmeta.write_text("Trait\tDirection\nLesion\tlower\nYield\thigher\n", encoding="utf-8")
        site = self.root / "site.yaml"
        site.write_text(yaml.safe_dump(self._make_site_cfg()), encoding="utf-8")
        run = self.root / "meta_run"
        args = argparse.Namespace(
            site=site, table=phe, traits=None, study_size=None, study_plan=None,
            panel=None, bpea=False, heritability=None, trait_meta=tmeta,
            vcf=self.root / "raw.vcf.gz", keep_samples=self.root / "keep.txt",
        )
        initialize(args, run)
        cfg = yaml.safe_load((run / "config/config.yaml").read_text(encoding="utf-8"))
        self.assertTrue((run / "input/trait_meta.tsv").is_file())
        self.assertEqual(cfg["input"]["trait_meta"], str(run / "input/trait_meta.tsv"))
        self.assertNotIn("trait_meta", shared_settings(cfg)["input"])
        self.assertEqual(panel_defaults(cfg).get("trait_meta"), run / "input/trait_meta.tsv")

        # 3) Composite_Score excludes undeclared traits
        n = 60
        sids = [f"S{i}" for i in range(n)]
        rng = np.random.default_rng(7)
        g_vec = np.array([0.0 if i < 30 else 2.0 for i in range(n)])
        vals = pd.DataFrame({
            "DeclaredLow": 10.0 - 2.0 * g_vec + rng.normal(0, 0.2, n),
            "Undeclared": 5.0 + 2.0 * g_vec + rng.normal(0, 0.2, n),
        }, index=pd.Index(sids, name="Taxa"))
        panel = SimpleNamespace(
            index=lambda s: 0, a1=["A"], a2=["G"],
            dosages=lambda idxs: g_vec.reshape(1, -1),
        )
        qtls = [
            {"Trait": "DeclaredLow", "QTL_ID": "Q1", "Evidence_Tier": "Tier 1", "CHR": 1, "Rep_SNP": "snp1", "Rep_BP": 1000, "Min_P": "1e-10"},
            {"Trait": "Undeclared", "QTL_ID": "Q2", "Evidence_Tier": "Tier 1", "CHR": 1, "Rep_SNP": "snp1", "Rep_BP": 1000, "Min_P": "1e-10"},
        ]
        batch = SimpleNamespace(samples=sids, values=vals, cfg={"random_seed": 2026}, names=["DeclaredLow", "Undeclared"])
        # Case A: neither trait declared -> Composite_N_Traits == 0 and Composite_Score is NA
        opts_none = choices({"plots": "tables"}, ["DeclaredLow", "Undeclared"], ["gemma_lmm"])
        atlas_none = Atlas(opts_none, sids, {s: "G1" for s in sids})
        out_a = self.root / "mat_none"
        out_a.mkdir()
        summarize_materials(batch, atlas_none, panel, qtls, [], [], out_a, 1)
        df_a = pd.read_csv(out_a / "Allele_Scores_All.tsv", sep="\t")
        self.assertTrue((df_a["Composite_N_Traits"] == 0).all())
        self.assertTrue(df_a["Composite_Score"].isna().all())
        with (out_a / "Top20_Accessions.tsv").open(encoding="utf-8") as fh:
            top_a = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(top_a, [])

        # Case B: only DeclaredLow declared -> Composite_N_Traits == 1 (excludes Undeclared)
        opts_one = choices({"plots": "tables", "lower": "DeclaredLow"}, ["DeclaredLow", "Undeclared"], ["gemma_lmm"])
        atlas_one = Atlas(opts_one, sids, {s: "G1" for s in sids})
        out_b = self.root / "mat_one"
        out_b.mkdir()
        summarize_materials(batch, atlas_one, panel, qtls, [], [], out_b, 1)
        df_b = pd.read_csv(out_b / "Allele_Scores_All.tsv", sep="\t")
        self.assertTrue((df_b["Composite_N_Traits"] == 1).all())
        self.assertTrue(df_b["Composite_Score"].notna().all())
        with (out_b / "Top20_Accessions.tsv").open(encoding="utf-8") as fh:
            top_b = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(top_b), 20)
        self.assertTrue(all(r["Trait"] == "DeclaredLow" for r in top_b))

    def test_dry_run_resume_and_sbatch_host_python_resolution(self):
        """--dry-run works on partial outputs; --resume passes --rerun-incomplete; sbatch auto-picks host_python."""
        phe = self.root / "traits.tsv"
        phe.write_text("ID\tT1\n" + "".join(f"S{i}\t{i}\n" for i in range(60)), encoding="utf-8")
        site = self.root / "site.yaml"
        site.write_text(yaml.safe_dump(self._make_site_cfg()), encoding="utf-8")
        run = self.root / "runs/demo"
        args_init = argparse.Namespace(
            site=site, table=phe, traits=None, study_size=None, study_plan=None,
            panel=None, bpea=False, heritability=None,
            vcf=self.root / "raw.vcf.gz", keep_samples=self.root / "keep.txt",
        )
        initialize(args_init, run)
        # Create fake passed Stage00 + partial Stage04 output
        (run / "Stage00").mkdir()
        cfg_bytes = (run / "config/config.yaml").read_bytes()
        (run / "Stage00/env_versions.json").write_text(json.dumps({
            "status": "PASS",
            "config_sha256": hashlib.sha256(cfg_bytes).hexdigest(),
            "use_bpea": False,
        }), encoding="utf-8")
        partial = run / "output/Stage02_Phenotype"
        partial.mkdir(parents=True)
        (partial / "partial.tmp").write_text("x", encoding="utf-8")

        # 1) Without --resume and dry_run=False -> still blocked
        with self.assertRaisesRegex(ValueError, "Stage output exists"):
            execute(argparse.Namespace(step="02", dry_run=False, resume=False, local=1), run)

        # 2) With dry_run=True -> allowed!
        with patch("gwas.subprocess.run") as mock_run, self.assertRaises(SystemExit) as cm:
            mock_run.return_value.returncode = 0
            execute(argparse.Namespace(step="02", dry_run=True, resume=False, local=1), run)
        self.assertEqual(cm.exception.code, 0)
        self.assertIn("--dry-run", mock_run.call_args.args[0])

        # 3) With resume=True -> allowed and passes --rerun-incomplete (and Stage00 allows existing dir)
        with patch("gwas.subprocess.run") as mock_run, self.assertRaises(SystemExit) as cm:
            mock_run.return_value.returncode = 0
            execute(argparse.Namespace(step="02", dry_run=False, resume=True, local=1), run)
        self.assertEqual(cm.exception.code, 0)
        self.assertIn("--rerun-incomplete", mock_run.call_args.args[0])

        with patch("gwas.subprocess.run") as mock_run, self.assertRaises(SystemExit) as cm:
            mock_run.return_value.returncode = 0
            execute(argparse.Namespace(step="00", dry_run=False, resume=True, local=2), run)
        self.assertEqual(cm.exception.code, 0)
        self.assertIn("--local", mock_run.call_args.args[0])

        # 4) slurm/stage.sbatch picks host_python from runs/demo/config/config.yaml over broken PATH python3
        good_py = self.root / "good_py"
        good_py.write_text('#!/bin/bash\nprintf "GOOD_PY:%s\\n" "$*"\n', encoding="utf-8")
        good_py.chmod(0o755)
        bad_dir = self.root / "bad_bin"
        bad_dir.mkdir()
        bad_py = bad_dir / "python3"
        bad_py.write_text('#!/bin/bash\necho "BAD_PY" >&2; exit 99\n', encoding="utf-8")
        bad_py.chmod(0o755)
        cfg = yaml.safe_load((run / "config/config.yaml").read_text(encoding="utf-8"))
        cfg["runtime"]["host_python"] = str(good_py)
        (run / "config/config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
        env = dict(os.environ, PATH=f"{bad_dir}:{os.environ['PATH']}", SLURM_SUBMIT_DIR=str(self.root))
        env.pop("GWAS_PYTHON", None)
        res = subprocess.run(["bash", str(ROOT / "slurm/stage.sbatch"), "demo", "04", "--resume"],
                             cwd=self.root, env=env, capture_output=True, text=True, check=True)
        self.assertEqual(res.stdout.strip(), "GOOD_PY:gwas.py step demo 04 --resume")

    def test_real_gapit_blink_and_mlmm_drivers(self):
        """End-to-end real GAPIT 4.1.0 execution of run_blink.R and run_mlmm.R on a small synthetic PLINK panel."""
        plink = shutil.which("plink")
        rscript = os.environ.get("GWAS_TEST_BLINK_RSCRIPT") or shutil.which("Rscript")
        rlibs = os.environ.get("GWAS_TEST_RLIBS", "")
        site_yazhou = ROOT / "config/site.yazhou.yaml"
        if site_yazhou.is_file() and not rlibs:
            scfg = yaml.safe_load(site_yazhou.read_text(encoding="utf-8")) or {}
            rt = scfg.get("runtime") or {}
            rscript = rt.get("blink_rscript", rscript)
            rlibs = rt.get("r_libs_dir", rlibs)
            plink = rt.get("host_plink", plink)
        if not (plink and Path(plink).is_file() and rscript and Path(rscript).is_file() and rlibs and (Path(rlibs) / "GAPIT/DESCRIPTION").is_file()):
            self.skipTest("GAPIT 4.1.0 R environment or PLINK not available")

        rng = np.random.default_rng(42)
        n_samples, n_snps = 64, 30
        # Build synthetic PED/MAP: SNP 0 is invariant (all A A), SNP 5 is causal
        geno = rng.choice([0, 2], size=(n_samples, n_snps), p=[0.5, 0.5])
        geno[:, 0] = 0  # invariant marker -> must be caught in invariant.tsv
        mp = self.root / "hd.map"
        mp.write_text("".join(f"1\tChr1__{10000 + j * 5000}\t0\t{10000 + j * 5000}\n" for j in range(n_snps)), encoding="utf-8")
        ped = self.root / "hd.ped"
        ped_lines = []
        for i in range(n_samples):
            alleles = ["A A" if geno[i, j] == 0 else "G G" for j in range(n_snps)]
            ped_lines.append(f"S{i}\tS{i}\t0\t0\t1\t-9\t" + "\t".join(alleles) + "\n")
        ped.write_text("".join(ped_lines), encoding="utf-8")
        prefix = self.root / "hd"
        subprocess.run([plink, "--file", str(prefix), "--make-bed", "--out", str(prefix)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # Phenotype with strong signal at SNP 5 + noise
        y = 10.0 + 3.0 * geno[:, 5] + rng.normal(0, 1.0, n_samples)
        phe = self.root / "pheno.tsv"
        phe.write_text("Taxa\tDemoTrait\n" + "".join(f"S{i}\t{y[i]:.6f}\n" for i in range(n_samples)), encoding="utf-8")
        pcs = self.root / "pcs.tsv"
        pc_mat = rng.normal(0, 1, size=(n_samples, 2))
        pcs.write_text("Taxa\tPC1\tPC2\n" + "".join(f"S{i}\t{pc_mat[i,0]:.6f}\t{pc_mat[i,1]:.6f}\n" for i in range(n_samples)), encoding="utf-8")
        cmap = self.root / "chrom.mapid"
        cmap.write_text("Chr1\t1\n1\t1\n", encoding="utf-8")
        ids_file = self.root / "ids.txt"
        ids_file.write_text("".join(f"S{i}\tS{i}\n" for i in range(n_samples)), encoding="utf-8")
        # Positive-definite symmetric kinship K
        Z = (geno[:, 1:] - geno[:, 1:].mean(axis=0)) / np.maximum(geno[:, 1:].std(axis=0), 1e-6)
        K = (Z @ Z.T) / Z.shape[1] + 0.05 * np.eye(n_samples)
        kin_file = self.root / "kin.txt"
        np.savetxt(kin_file, K, fmt="%.8f", delimiter="\t")

        reader = ROOT / "workflow/scripts/stage05/gapit_input.R"
        out_blink = self.root / "out_blink"
        out_blink.mkdir()
        subprocess.run(
            [
                rscript, "--vanilla", str(ROOT / "workflow/scripts/stage05/run_blink.R"),
                str(prefix), str(phe), str(cmap), str(pcs), "DemoTrait",
                str(out_blink), "2026", str(rlibs), str(reader),
            ],
            check=True, capture_output=True, text=True, timeout=180,
        )
        blink_csv = out_blink / "BLINK.Kansas.DemoTrait.csv"
        self.assertTrue(blink_csv.is_file())
        with (out_blink / "invariant.tsv").open(encoding="utf-8") as fh:
            inv_blink = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual([r["SNP"] for r in inv_blink], ["Chr1__10000"])
        with blink_csv.open(encoding="utf-8") as fh:
            blink_rows = list(csv.DictReader(fh))
        self.assertEqual(len(blink_rows), n_snps - 1)

        out_mlmm = self.root / "out_mlmm"
        out_mlmm.mkdir()
        subprocess.run(
            [
                rscript, "--vanilla", str(ROOT / "workflow/scripts/stage05/run_mlmm.R"),
                str(prefix), str(phe), str(pcs), str(kin_file), str(ids_file), "DemoTrait",
                str(out_mlmm), "2026", str(rlibs), str(reader),
            ],
            check=True, capture_output=True, text=True, timeout=180,
        )
        self.assertTrue((out_mlmm / "mlmm.tsv").is_file())
        self.assertTrue((out_mlmm / "steps.tsv").is_file())
        self.assertTrue((out_mlmm / "selected.tsv").is_file())
        with (out_mlmm / "invariant.tsv").open(encoding="utf-8") as fh:
            inv_mlmm = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual([r["SNP"] for r in inv_mlmm], ["Chr1__10000"])
        with (out_mlmm / "mlmm.tsv").open(encoding="utf-8") as fh:
            mlmm_rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mlmm_rows), n_snps - 1)
        # Planted strong causal SNP Chr1__35000 (index 5) should have tiny P in both BLINK and MLMM
        blink_p = {r["SNP"]: float(r["P.value"]) for r in blink_rows}
        mlmm_p = {r["SNP"]: float(r["pval"]) for r in mlmm_rows}
        self.assertLess(blink_p["Chr1__35000"], 1e-4)
        self.assertLess(mlmm_p["Chr1__35000"], 1e-4)


    def test_susie_summary_records_actual_iterations_and_tausq_flag(self):
        """run_susie_inf_psd.py reports actual iterations in maxiter_used/iterations_used and tausq_at_lower_bound."""
        src = (ROOT / "workflow/scripts/stage09/run_susie_inf_psd.py").read_text(encoding="utf-8")
        self.assertIn('"maxiter_limit": used_maxiter', src)
        self.assertIn('"iterations_used": actual_iters', src)
        self.assertIn('"tausq_at_lower_bound": bool(', src)
        # Also verify Stage12 finemapping_counts counts tausq_at_lower_bound without breaking window_notes
        from workflow.scripts.stage12.delivery import finemapping_counts
        counts = finemapping_counts([
            {"status": "OK", "notes": [], "tausq_at_lower_bound": True},
            {"status": "OK", "notes": [], "tausq_at_lower_bound": False},
        ])
        self.assertEqual(counts["SuSiE_TauSq_LowerBound"], 1)
        self.assertEqual(counts["SuSiE_Windows"], 2)

if __name__ == "__main__":
    unittest.main()
