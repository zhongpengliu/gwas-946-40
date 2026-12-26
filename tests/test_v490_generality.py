"""Option 2 (v4.9.0) generality tests: multi-reference rice coordinates, RAP-DB/custom gene IDs,
3D/4D RicePilaf modes, geometric cross-window attribution, direction safety, generic metadata, and cluster guards."""
from __future__ import annotations

import argparse
import csv
import json
import os
import pickle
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

from gwas import ROOT, execute, initialize
from workflow.genome_meta import (
    NIPPONBARE_LENGTHS, canonical_gene_id, is_nipponbare_coordinate_system,
    load_ricepilaf_id_aliases, normalize_subspecies, read_fasta_chrom_lengths,
)
from workflow.models import VERSION, V48_SOURCES, V49_SOURCES, validate_models
from workflow.scripts.stage13.candidate_review import FIELDS, LEGACY_FIELDS, collect
from workflow.scripts.stage15.genome import LENGTH, Panel, configure_genome_lengths, span


class V490GeneralityTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.addCleanup(lambda: configure_genome_lengths(None, explicit=False))

    def _make_site_cfg(self, extra_models=None, drop_ricepilaf_runtime=False):
        cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text(encoding="utf-8"))
        cfg["models"].update(extra_models or {})
        cfg["runtime"]["host_python"] = sys.executable
        cfg["runtime"]["plot_python"] = sys.executable
        cfg["runtime"]["snakemake_bin"] = shutil.which("snakemake") or "snakemake"
        if shutil.which("plink"):
            cfg["runtime"]["host_plink"] = shutil.which("plink")
        if drop_ricepilaf_runtime:
            cfg["runtime"].pop("ricepilaf_dir", None)
            cfg["runtime"].pop("ricepilaf_conda_env", None)
        return cfg

    def test_zg_blup_boundary_truncation_resolved_by_geometric_clearance_and_propagated_to_stage13(self):
        """Reproduces ZG_BLUP QTL_Chr1_38.11Mb: truncated w2 fake CS2 cannot outvote full-peak w3."""
        self.assertEqual(VERSION, "4.9.0")
        self.assertIn("4.9.0", V49_SOURCES)
        self.assertIn("4.8.1", V48_SOURCES)

        base = self.root / "traits/ZG_BLUP/no_bpea"
        s08 = base / "Stage08_Consensus"
        s11 = base / "Stage11_Gene_Haplotype_Valid"
        s08.mkdir(parents=True)
        s11.mkdir(parents=True)

        gff = self.root / "msu7.gff3"
        gff.write_text(
            "Chr1\tMSU\tgene\t37929000\t37932000\t.\t+\t.\tID=LOC_Os01g65370;Note=boundary_gene\n"
            "Chr1\tMSU\tgene\t37957500\t37960000\t.\t+\t.\tID=LOC_Os01g65400;Note=true_cs_gene\n",
            encoding="utf-8",
        )
        windows = s08 / "tier12_windows.tsv"
        windows.write_text(
            "name\tQTL_ID\tchrom\tstart\tend\n"
            "QTL_Chr1_38.11Mb_w2\tQTL_Chr1_38.11Mb\t1\t37505963\t37976212\n"
            "QTL_Chr1_38.11Mb_w3\tQTL_Chr1_38.11Mb\t1\t37845736\t38212582\n",
            encoding="utf-8",
        )
        import hashlib
        hdr = "window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full\n"
        w2_r1 = "QTL_Chr1_38.11Mb_w2\tQTL_Chr1_38.11Mb\tChr1__37930378\t1\t37930378\t-0.4\t0.1\t-4.0\t0.0828673\tCS2\tYes\tA\tG\t-4.0\tmatched\t0.0828673\n"
        w2_r2 = "QTL_Chr1_38.11Mb_w2\tQTL_Chr1_38.11Mb\tChr1__37958818\t1\t37958818\t-0.5\t0.1\t-5.0\t0.307305\tCS1\tYes\tA\tG\t-5.0\tmatched\t0.307305\n"
        w3_r1 = "QTL_Chr1_38.11Mb_w3\tQTL_Chr1_38.11Mb\tChr1__37930378\t1\t37930378\t-0.4\t0.1\t-4.0\t0.001874\t\tYes\tA\tG\t-4.0\tmatched\t0.001874\n"
        w3_r2 = "QTL_Chr1_38.11Mb_w3\tQTL_Chr1_38.11Mb\tChr1__37958818\t1\t37958818\t-0.5\t0.1\t-5.0\t0.0778474\tCS1\tYes\tA\tG\t-5.0\tmatched\t0.0778474\n"
        pips = self.root / "susie_all_pips.tsv"
        pips.write_text(hdr + w2_r1 + w2_r2 + w3_r1 + w3_r2, encoding="utf-8")
        def _sha(lines):
            return hashlib.sha256("".join(l.split("\t", 2)[2] for l in lines).encode()).hexdigest()
        (self.root / "susie_summary.json").write_text(json.dumps([
            {"window": "QTL_Chr1_38.11Mb_w2", "QTL_ID": "QTL_Chr1_38.11Mb", "status": "OK", "converged": True,
             "n_snps": 2, "input_mode": "matched", "source_batch": "b1", "phenotype_file": "trait.ZG_BLUP.txt",
             "pip_sha256": _sha([hdr, w2_r1, w2_r2])},
            {"window": "QTL_Chr1_38.11Mb_w3", "QTL_ID": "QTL_Chr1_38.11Mb", "status": "OK", "converged": True,
             "n_snps": 2, "input_mode": "matched", "source_batch": "b1", "phenotype_file": "trait.ZG_BLUP.txt",
             "pip_sha256": _sha([hdr, w3_r1, w3_r2])},
        ]), encoding="utf-8")
        magma = self.root / "magma.tsv"
        magma.write_text("GENE\tP\tBH_FDR\nLOC_Os01g65370\t0.0002\t0.01\nLOC_Os01g65400\t0.0001\t0.005\n", encoding="utf-8")
        ann = self.root / "ann.vcf"
        ann.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
        gwas = self.root / "gwas.tsv"
        gwas.write_text("SNP\tCHR\tBP\tP\n", encoding="utf-8")
        rp_dir = self.root / "rp"
        rp_dir.mkdir()
        (rp_dir / "ricepilaf_top_genes.tsv").write_text("name\tQTL_ID\tGene\trank\tcombined_score\n", encoding="utf-8")
        cfg = self._make_site_cfg()
        cfg["project_dir"] = str(self.root)
        cfg["output_dir"] = str(self.root / "runs/b1/output")
        cfg["traits"]["gwas_traits"] = ["ZG_BLUP"]
        cfg_p = self.root / "cfg.yaml"
        cfg_p.write_text(yaml.safe_dump(cfg), encoding="utf-8")

        out_all = s11 / "Master_Gene_Prioritization_All.tsv"
        out_top = s11 / "Top_Candidate_Genes_Per_QTL.tsv"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage11/gene_triangulation.py"),
                "--config", str(cfg_p), "--trait", "ZG_BLUP", "--windows-tsv", str(windows), "--gff3", str(gff),
                "--susie-pips", str(pips), "--magma-fdr", str(magma), "--ann-vcf", str(ann),
                "--gwas-mlm", str(gwas), "--ricepilaf-dir", str(rp_dir),
                "--out-all", str(out_all), "--out-top", str(out_top), "--workers", "1",
            ],
            check=True, capture_output=True, text=True,
        )
        with out_top.open(encoding="utf-8") as fh:
            rows = {r["Gene_ID"]: r for r in csv.DictReader(fh, delimiter="\t")}
        # LOC_Os01g65370 has 84.3 kb clearance in w3 vs 46.2 kb in w2 -> primary window is w3 (Dim1=0, DISCORDANT_DIM1)
        g65370 = rows["LOC_Os01g65370"]
        self.assertEqual(g65370["Window"], "QTL_Chr1_38.11Mb_w3")
        self.assertEqual(g65370["Evidence_Window"], "QTL_Chr1_38.11Mb_w3")
        self.assertEqual(g65370["Dim1"], "0")
        self.assertEqual(g65370["In_CS"], "No")
        self.assertTrue(g65370["Cross_Window_PIP_Note"].startswith("DISCORDANT_DIM1(QTL_Chr1_38.11Mb_w2:"))
        # LOC_Os01g65400 also belongs to w3 (112.5 kb vs 18.0 kb) and is in CS1 in BOTH windows -> CONSISTENT, Dim1=1
        g65400 = rows["LOC_Os01g65400"]
        self.assertEqual(g65400["Evidence_Window"], "QTL_Chr1_38.11Mb_w3")
        self.assertEqual(g65400["Dim1"], "1")
        self.assertEqual(g65400["Cross_Window_PIP_Note"], "CONSISTENT")

        # Verify Stage 13 candidate_review.collect propagates the 4 window provenance fields
        (s08 / "Master_QTL_Consensus.tsv").write_text(
            "QTL_ID\tEvidence_Tier\tN_Pheno\tRep_SNP\tQC_Flag\tPrimary_Model_Min_P\tPass_StudyWide_Bonf\tSource_Batch\tSource_Trait\n"
            "QTL_Chr1_38.11Mb\tTier 1\t900\tChr1__38112582\tPASS\t1e-10\tYes\tb1\tZG_BLUP\n",
            encoding="utf-8",
        )
        (s11 / "Top_Gene_Haplotype_Contrasts.tsv").write_text(
            "QTL_ID\tGene_ID\tN_Typed_Pheno\tN_Typed_Haps\tHap_Test_Status\tQK_Net_Contrast_P\tQK_FDR_Trait\t"
            "Depth_Status\tUntyped_Test_Status\tUntyped_Sensitivity_QK_P\tSource_Batch\tSource_Trait\n"
            "QTL_Chr1_38.11Mb\tLOC_Os01g65400\t850\t2\tOK\t0.001\t0.002\tPASS\tOK\t0.5\tb1\tZG_BLUP\n"
            "QTL_Chr1_38.11Mb\tLOC_Os01g65370\t850\t2\tOK\t0.02\t0.02\tPASS\tOK\t0.5\tb1\tZG_BLUP\n",
            encoding="utf-8",
        )
        collected = {r["Gene_ID"]: r for r in collect("ZG_BLUP", base, batch="b1", mode="matched")}
        self.assertEqual(collected["LOC_Os01g65370"]["Evidence_Window"], "QTL_Chr1_38.11Mb_w3")
        self.assertTrue(collected["LOC_Os01g65370"]["Cross_Window_PIP_Note"].startswith("DISCORDANT_DIM1("))
        for wf in ("Covering_Windows", "Evidence_Window", "SuSiE_Window_Status", "Cross_Window_PIP_Note"):
            self.assertIn(wf, FIELDS)
            self.assertNotIn(wf, LEGACY_FIELDS)

    def test_rapdb_gff3_bridges_to_ricepilaf_4d_and_known_gene_catalog(self):
        """RAP-DB (Os01g0100400 / gene:Os01g0100400) bridges automatically to MSU7 RicePilaf scores and catalogs."""
        self.assertEqual(canonical_gene_id("gene:Os01g0100400-01"), "Os01g0100400")
        self.assertEqual(canonical_gene_id("LOC_Os01g01030.1"), "LOC_Os01g01030")
        self.assertEqual(canonical_gene_id("OsMH63_01G001230.t1"), "OsMH63_01G001230")

        rp_install = self.root / "fake_ricepilaf"
        pkl_dir = rp_install / "static/app_data/gene_id_mapping/iric_mapping"
        pkl_dir.mkdir(parents=True)
        with (pkl_dir / "msu_to_iric.pickle").open("wb") as fh:
            pickle.dump({"LOC_Os01g01030": "Os01g0100400"}, fh)
        aliases = load_ricepilaf_id_aliases(rp_install)
        self.assertEqual(aliases["LOC_Os01g01030"], "Os01g0100400")
        self.assertEqual(aliases["Os01g0100400"], "LOC_Os01g01030")

        gff = self.root / "rapdb.gff3"
        gff.write_text("Chr01\tRAP\tgene\t10000\t12500\t.\t-\t.\tID=gene:Os01g0100400;Description=R_gene\n", encoding="utf-8")
        windows = self.root / "win.tsv"
        windows.write_text("name\tQTL_ID\tchrom\tstart\tend\nQ1_w1\tQ1\t1\t5000\t20000\n", encoding="utf-8")
        pips = self.root / "susie_all_pips.tsv"
        pips.write_text(
            "window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full\n"
            "Q1_w1\tQ1\tChr1__11000\t1\t11000\t0.8\t0.1\t8.0\t0.55\tCS1\tYes\tA\tG\t8.0\tmatched\t0.55\n",
            encoding="utf-8",
        )
        (self.root / "susie_summary.json").write_text(
            json.dumps([{"window": "Q1_w1", "QTL_ID": "Q1", "status": "OK", "converged": True, "n_snps": 1}]),
            encoding="utf-8",
        )
        magma = self.root / "magma.tsv"
        magma.write_text("GENE\tP\tBH_FDR\ngene:Os01g0100400\t0.0001\t0.01\n", encoding="utf-8")
        ann = self.root / "ann.vcf"
        ann.write_text(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "Chr1\t11000\tChr1__11000\tA\tG\t.\tPASS\tANN=G|missense_variant|MODERATE|SYM|gene:Os01g0100400|transcript|T1|protein_coding|1/2|c.1A>G|p.Lys1Glu|||||\n",
            encoding="utf-8",
        )
        gwas = self.root / "gwas.tsv"
        gwas.write_text("SNP\tCHR\tBP\tP\nChr1__11000\t1\t11000\t1e-8\n", encoding="utf-8")
        rp_out = self.root / "rp_out"
        rp_out.mkdir()
        (rp_out / "ricepilaf_top_genes.tsv").write_text(
            "name\tQTL_ID\tGene\trank\tcombined_score\nQ1_w1\tQ1\tLOC_Os01g01030\t1\t42.5\n",
            encoding="utf-8",
        )
        cfg = self._make_site_cfg()
        cfg["runtime"]["ricepilaf_dir"] = str(rp_install)
        cfg_p = self.root / "cfg.yaml"
        cfg_p.write_text(yaml.safe_dump(cfg), encoding="utf-8")
        out_all = self.root / "all.tsv"
        out_top = self.root / "top.tsv"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage11/gene_triangulation.py"),
                "--config", str(cfg_p), "--windows-tsv", str(windows), "--gff3", str(gff),
                "--susie-pips", str(pips), "--magma-fdr", str(magma), "--ann-vcf", str(ann),
                "--gwas-mlm", str(gwas), "--ricepilaf-dir", str(rp_out),
                "--out-all", str(out_all), "--out-top", str(out_top), "--workers", "1",
            ],
            check=True, capture_output=True, text=True,
        )
        with out_top.open(encoding="utf-8") as fh:
            top = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(top), 1)
        self.assertEqual(top[0]["Gene_ID"], "Os01g0100400")
        self.assertEqual(top[0]["RicePilaf_Rank"], "1")
        self.assertEqual(top[0]["Dim4"], "1")
        self.assertEqual(top[0]["Evidence_Dimensions_Met"], "4")

    def test_non_nipponbare_assembly_coordinate_guard_3d_mode_and_dynamic_stage15_bounds(self):
        """Non-Nipponbare rice reference rejects default ricepilaf:true, runs 3D with --no-ricepilaf, and expands Stage 15 bounds."""
        fasta = self.root / "MH63.fa"
        fasta.write_text(">Chr01\nACGT\n", encoding="utf-8")
        fai = self.root / "MH63.fa.fai"
        mh63_lens = {**NIPPONBARE_LENGTHS, 1: 45_200_000, 2: 36_800_000}
        fai.write_text("".join(f"Chr{c:02d}\t{mh63_lens[c]}\t0\t60\t61\n" for c in range(1, 13)), encoding="utf-8")

        obs_lens = read_fasta_chrom_lengths(fasta)
        self.assertEqual(obs_lens[1], 45_200_000)
        ok_nb, reason = is_nipponbare_coordinate_system(obs_lens)
        self.assertFalse(ok_nb)
        self.assertIn("Chr1", reason)

        phe = self.root / "phe.tsv"
        phe.write_text("ID\tT1\n" + "".join(f"S{i}\t{i}\n" for i in range(60)), encoding="utf-8")
        gff = self.root / "mh63.gff3"
        gff.write_text("Chr01\tMH63\tgene\t44500000\t44503000\t.\t+\t.\tID=OsMH63_01G050000;Note=NBS_LRR\n", encoding="utf-8")
        cmap = self.root / "chrom.mapid"
        cmap.write_text("".join(f"Chr{c:02d}\t{c}\n" for c in range(1, 13)), encoding="utf-8")

        site_cfg = self._make_site_cfg(drop_ricepilaf_runtime=True)
        site_cfg["input"]["ref_fasta"] = str(fasta)
        site_cfg["input"]["ref_gff3"] = str(gff)
        site_cfg["input"]["chrom_map"] = str(cmap)
        site = self.root / "site_mh63.yaml"
        site.write_text(yaml.safe_dump(site_cfg), encoding="utf-8")

        # 1) Default ricepilaf: true must fail with clear coordinate or runtime guidance
        site_with_rp = self._make_site_cfg()
        site_with_rp["input"]["ref_fasta"] = str(fasta)
        site_with_rp["input"]["ref_gff3"] = str(gff)
        site_with_rp["input"]["chrom_map"] = str(cmap)
        site_rp_file = self.root / "site_mh63_rp.yaml"
        site_rp_file.write_text(yaml.safe_dump(site_with_rp), encoding="utf-8")
        args_bad = argparse.Namespace(
            site=site_rp_file, table=phe, traits=None, study_size=None, study_plan=None,
            panel=None, bpea=False, ricepilaf=None, heritability=None, trait_meta=None,
            vcf=self.root / "raw.vcf.gz", keep_samples=self.root / "keep.txt",
        )
        with self.assertRaisesRegex(ValueError, "--no-ricepilaf"):
            initialize(args_bad, self.root / "bad_run")

        # 2) --no-ricepilaf succeeds without ricepilaf_dir / ricepilaf_conda_env in site.yaml
        run_3d = self.root / "mh63_run"
        args_ok = argparse.Namespace(
            site=site, table=phe, traits=None, study_size=None, study_plan=None,
            panel=None, bpea=False, ricepilaf=False, heritability=None, trait_meta=None,
            vcf=self.root / "raw.vcf.gz", keep_samples=self.root / "keep.txt",
        )
        initialize(args_ok, run_3d)
        cfg_3d = yaml.safe_load((run_3d / "config/config.yaml").read_text(encoding="utf-8"))
        self.assertFalse(cfg_3d["models"]["ricepilaf"])
        validate_models(cfg_3d)

        # 3) Stage 11 3D scoring works without --ricepilaf-dir and emits RicePilaf_Rank=DISABLED
        windows = self.root / "win3d.tsv"
        windows.write_text("name\tQTL_ID\tchrom\tstart\tend\nQM_w1\tQM\t1\t44400000\t44600000\n", encoding="utf-8")
        pips = self.root / "susie_all_pips.tsv"
        pips.write_text(
            "window\tQTL_ID\tSNP\tCHR\tPOS\tBETA\tSE\tz\tPIP\tcs_id\tconverged\tEffect_Allele\tOther_Allele\tz_input\tSuSiE_Input\tPIP_Full\n"
            "QM_w1\tQM\tChr1__44501000\t1\t44501000\t0.9\t0.1\t9.0\t0.82\tCS1\tYes\tA\tG\t9.0\tmatched\t0.82\n",
            encoding="utf-8",
        )
        (self.root / "susie_summary.json").write_text(
            json.dumps([{"window": "QM_w1", "QTL_ID": "QM", "status": "OK", "converged": True, "n_snps": 1}]),
            encoding="utf-8",
        )
        magma = self.root / "magma3d.tsv"
        magma.write_text("GENE\tP\tBH_FDR\nOsMH63_01G050000\t0.0001\t0.01\n", encoding="utf-8")
        ann = self.root / "ann3d.vcf"
        ann.write_text(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "Chr01\t44501000\tChr1__44501000\tA\tG\t.\tPASS\tANN=G|stop_gained|HIGH|OsMH63_01G050000|OsMH63_01G050000|transcript|T1|protein_coding|1/1|c.10A>G|p.Arg4*|||||\n",
            encoding="utf-8",
        )
        gwas = self.root / "gwas3d.tsv"
        gwas.write_text("SNP\tCHR\tBP\tP\nChr1__44501000\t1\t44501000\t1e-12\n", encoding="utf-8")
        out_all = self.root / "all3d.tsv"
        out_top = self.root / "top3d.tsv"
        subprocess.run(
            [
                sys.executable, str(ROOT / "workflow/scripts/stage11/gene_triangulation.py"),
                "--config", str(run_3d / "config/config.yaml"), "--windows-tsv", str(windows), "--gff3", str(gff),
                "--susie-pips", str(pips), "--magma-fdr", str(magma), "--ann-vcf", str(ann),
                "--gwas-mlm", str(gwas), "--out-all", str(out_all), "--out-top", str(out_top), "--workers", "1",
            ],
            check=True, capture_output=True, text=True,
        )
        with out_top.open(encoding="utf-8") as fh:
            top3d = list(csv.DictReader(fh, delimiter="\t"))[0]
        self.assertEqual(top3d["Gene_ID"], "OsMH63_01G050000")
        self.assertEqual(top3d["RicePilaf_Rank"], "DISABLED")
        self.assertEqual(top3d["RicePilaf_Score"], "NA")
        self.assertEqual(top3d["Dim4"], "0")
        self.assertEqual(top3d["Evidence_Dimensions_Met"], "3")

        # 4) Stage 15 dynamic genome lengths accept Chr1:44,500,000 (> MSU7 43.27 Mb) and reject > 45.20 Mb
        from workflow.scripts.stage15.annotations import catalog as read_catalog
        from workflow.scripts.stage15.methods import evidence as methods_evidence
        from workflow.scripts.stage15.options import choices

        configure_genome_lengths(obs_lens, explicit=True)
        self.assertEqual(int(LENGTH[1]), 45_200_000)
        self.assertGreater(span(), sum(NIPPONBARE_LENGTHS.values()))
        opts_mh63 = choices({"loci": "T1:Chr1:44500000:100"}, ["T1"], ["gemma_lmm"])
        self.assertEqual(opts_mh63.loci, [("T1", 1, 44_500_000, 100)])
        with self.assertRaises(ValueError):
            choices({"loci": "T1:Chr1:45900000:100"}, ["T1"], ["gemma_lmm"])

        prefix = self.root / "mh63_panel"
        prefix.with_suffix(".bim").write_text("1\tsnp_hi\t0\t44501000\tA\tG\n", encoding="utf-8")
        panel = Panel(prefix, 4, 1)
        self.assertEqual(int(panel.bp[0]), 44_501_000)

        cat_tsv = self.root / "mh63_known.tsv"
        cat_tsv.write_text(
            "Gene_ID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\n"
            "OsMH63_01G050000\tXa_MH63\t抗病性\t1\t44500000\t44503000\n",
            encoding="utf-8",
        )
        cat = read_catalog(cat_tsv)
        self.assertIn("OsMH63_01G050000", cat)

        cn_m, en_m = methods_evidence(SimpleNamespace(cfg=cfg_3d, identity={"study_wide_n_traits": 1}))
        self.assertIn("0–3 分", cn_m)
        self.assertIn("With RicePilaf disabled", en_m)

        # 5) Full Stages 01..14 Snakemake DAG summary & dry-run with ricepilaf=False (and ricepilaf runtime keys absent)
        for p_in in (self.root / "raw.vcf.gz", self.root / "raw.vcf.gz.tbi", self.root / "raw.vcf.gz.csi"):
            p_in.write_text("", encoding="utf-8")
        (self.root / "keep.txt").write_text("S0\n", encoding="utf-8")
        (run_3d / "Stage00").mkdir(exist_ok=True)
        (run_3d / "Stage00/env_versions.json").write_text("{}", encoding="utf-8")
        if shutil.which("snakemake"):
            smk_bin = shutil.which("snakemake")
            out_3d = Path(cfg_3d["output_dir"])
            for idx in range(1, 15):
                stg = f"s{idx:02d}"
                summ = subprocess.run(
                    [
                        smk_bin, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                        "--cores", "2", "--summary", "--config", f"step={stg}",
                    ],
                    cwd=str(run_3d), capture_output=True, text=True, timeout=60,
                )
                self.assertEqual(summ.returncode, 0, f"{stg} summary failed: {summ.stdout}{summ.stderr}")
                files = [ln.split("\t")[0] for ln in summ.stdout.splitlines() if ln.startswith(str(out_3d) + "/")]
                self.assertTrue(files, f"{stg} produced no target files")
                self.assertFalse(any("ricepilaf" in f for f in files), f"{stg} unexpectedly scheduled ricepilaf: {files}")
                if idx in (10, 11, 12):
                    plan = subprocess.run(
                        [
                            smk_bin, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                            "--dry-run", "--printshellcmds", "--cores", "2", "--config", f"step={stg}",
                        ],
                        cwd=str(run_3d), capture_output=True, text=True, timeout=60,
                    )
                    self.assertEqual(plan.returncode, 0, f"{stg} dry-run failed: {plan.stdout}{plan.stderr}")
                    self.assertNotIn("--ricepilaf-dir", plan.stdout)
                    self.assertNotIn("--ricepilaf-ties", plan.stdout)
                for f in files:
                    fp = Path(f)
                    fp.parent.mkdir(parents=True, exist_ok=True)
                    fp.touch()

    def test_trait_meta_spelling_guard_generic_sample_metadata_and_resume_protections(self):
        """--trait-meta catches typos; Chinese/XI/GJ/custom subspecies work; Stage 00/15 --resume guards hold."""
        from workflow.scripts.downstream.pyramiding import allele_frequencies
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.options import choices

        # 1) --trait-meta spelling check at init
        phe = self.root / "phe.tsv"
        phe.write_text("ID\tT1_2018\tP6_2018\n" + "".join(f"S{i}\t{i}\t{i}\n" for i in range(60)), encoding="utf-8")
        bad_meta = self.root / "bad_meta.tsv"
        bad_meta.write_text("Trait\tDirection\nT1_2018\tlower\nP6_TYPO\tlower\n", encoding="utf-8")
        site = self.root / "site.yaml"
        site.write_text(yaml.safe_dump(self._make_site_cfg()), encoding="utf-8")
        args_typo = argparse.Namespace(
            site=site, table=phe, traits=None, study_size=None, study_plan=None,
            panel=None, bpea=False, ricepilaf=None, heritability=None, trait_meta=bad_meta,
            vcf=self.root / "raw.vcf.gz", keep_samples=self.root / "keep.txt",
        )
        with self.assertRaisesRegex(ValueError, "P6_2018"):
            initialize(args_typo, self.root / "typo_run")

        # Superset trait_meta (e.g. master 40-trait metadata for a 1-trait subset batch) must SUCCEED
        args_sub = argparse.Namespace(**{**vars(args_typo), "traits": ["T1_2018"]})
        run_sub = self.root / "runs/sub_run"
        initialize(args_sub, run_sub)

        # 2) Stage 15 --resume rejected, Stage 00 --resume blocked after Stage 12 manifest exists, PATH prepends host_python
        r15 = subprocess.run(
            [sys.executable, str(ROOT / "gwas.py"), "step", "sub_run", "15", "--resume"],
            cwd=str(self.root), capture_output=True, text=True,
        )
        self.assertNotEqual(r15.returncode, 0)
        self.assertIn("Stage 15", r15.stdout + r15.stderr)

        sealed = run_sub / "output/traits/T1_2018/no_bpea/Stage12_Final_Delivery"
        sealed.mkdir(parents=True)
        (sealed / "run_manifest.json").write_text("{}", encoding="utf-8")
        args_r00 = SimpleNamespace(name="sub_run", step="00", local=1, dry_run=False, resume=True)
        with patch.object(sys, "argv", ["gwas.py", "step", "sub_run", "00", "--resume"]):
            with self.assertRaisesRegex(ValueError, "Stage 12"):
                execute(args_r00, run_sub)

        # 3) Chinese sample metadata + XI/GJ aliases + custom 2-group subspecies differentiation
        self.assertEqual(normalize_subspecies("XI"), "Indica")
        self.assertEqual(normalize_subspecies("GJ"), "Japonica")
        self.assertEqual(normalize_subspecies("籼稻"), "Indica")
        self.assertEqual(normalize_subspecies("Temp_GJ"), "Temp_GJ")

        sids = [f"S{i}" for i in range(50)]
        cn_samples = self.root / "cn_samples.tsv"
        cn_samples.write_text(
            "Taxa\t亚种\t品种名\tZ编号\n"
            + "".join(f"S{i}\t{'XI' if i < 25 else 'GJ'}\t品{i}\tZ{i}\n" for i in range(50)),
            encoding="utf-8",
        )
        opts = choices({"sample_info": cn_samples}, ["T1_2018"], ["gemma_lmm"])
        atlas = Atlas(opts, sids, {s: "K1" for s in sids})
        self.assertEqual(atlas.samples.loc["S0", "Subspecies"], "Indica")
        self.assertEqual(atlas.samples.loc["S30", "Subspecies"], "Japonica")
        self.assertEqual(atlas.samples.loc["S0", "Name"], "品0")

        # Custom 2-group cohort (e.g. Temp_GJ vs Trop_GJ) without Indica/Japonica labels
        custom_meta = pd.DataFrame({
            "Taxa": sids,
            "Subspecies": ["Temp_GJ"] * 25 + ["Trop_GJ"] * 25,
            "Name": sids,
            "Code": sids,
        })
        geno = pd.DataFrame({"c0": [0.0] * 25 + [2.0] * 25}, index=sids)
        qtls = [{"Trait": "T1_2018", "QTL_ID": "Q1", "Evidence_Tier": "Tier 1", "CHR": 1, "Rep_SNP": "snp1", "Min_P": "1e-9"}]
        cols_diff, diff_rows, grp_a_ids, grp_b_ids = allele_frequencies(qtls, [], [], custom_meta, geno, {"snp1": ("c0", "A")})
        self.assertEqual(len(diff_rows), 1)
        self.assertIn("Group_A", cols_diff)
        self.assertEqual(diff_rows[0]["Group_A"], "Temp_GJ")
        self.assertEqual(diff_rows[0]["Group_B"], "Trop_GJ")
        self.assertEqual(diff_rows[0]["Wright_Fst"], "1.0000")


if __name__ == "__main__":
    unittest.main()
