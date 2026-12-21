"""Regression checks for direct model-lead support and the primary-model threshold."""
import csv
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/stage08/build_qtl_consensus.py"
HDR = "SNP\tCHR\tBP\tP\tMODEL\tSTAT\n"
GEMMA = "x\t1\t200000\t1e-10\tgemma_lmm\t6\n"
BLINK = "y\t1\t590000\t1e-8\tblink\tNA\n"
PLINK = shutil.which("plink1.9") or shutil.which("plink")


class ConsensusTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.tmp = Path(temp.name)
        self.config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        self.config["consensus"]["study_wide_n_traits"] = 40
        self.config["runtime"]["host_plink"] = str(self.tmp / "missing_plink")
        (self.tmp / "qc").write_text('{"bonf_p":5e-8,"p_eff":1e-7,"n_snps_M":1000000,"panel30k_snps":30000,"panel_hd_snps":200000,"bonf_alpha":0.05,"sugg_p":1e-6}')
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n"
                                        "x\t10\t0\t0.25\ny\t20\t0\t0.5\n")
        (self.tmp / "geno.bim").write_text("1 x 0 200000 A T\n1 y 0 590000 A G\n")

        (self.tmp / "geno.fam").write_text("".join(f"F{i} I{i} 0 0 0 -9\n" for i in range(40)))
        (self.tmp / "geno.bed").write_bytes(b"\x6c\x1b\x01" + bytes(2) + b"\xf0" + b"\xff"*7
                                            + bytes(5) + b"\xff"*5)
        self.phenotypes()

    def phenotypes(self, n_missing=0):
        (self.tmp / "phe").write_text("Taxa\tT\n" + "".join(
            f"I{i}\t{'NA' if i < n_missing else i}\n" for i in range(40)))

    def run_case(self, a=GEMMA, b=BLINK, n_qtl=1, remmax=()):
        (self.tmp / "a").write_text(HDR + a)
        (self.tmp / "b").write_text(HDR + b)
        (self.tmp / "cfg").write_text(yaml.safe_dump(self.config))
        subprocess.run([sys.executable, str(SCRIPT), "--config", "cfg", "--qc-json", "qc",
                        "--trait", "T", "--pheno-tsv", "phe", "--out-hit-qc", "hit.tsv",
                        "--var-stats", "stats", "--bfile", "geno", "--camp-a-sigs", "a",
                        "--camp-b-sigs", "b", "--out-master", "master", "--out-windows", "win",
                        "--out-bed", "intervals", "--out-epi-pairs", "epi", "--out-env-peaks", "env", *remmax],
                       cwd=self.tmp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
        with (self.tmp / "master").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), n_qtl)
        return rows[0]

    def test_weak_secondary_peak_has_its_own_interval_and_no_borrowed_support(self):
        # The left SNP is nominated by a single-locus model and FarmCPU.
        # An unrelated, smaller P from the right SNP must not bind both peaks.
        (self.tmp / "geno.bed").write_bytes(b"\x6c\x1b\x01" + b"\xfc"*10 + bytes(5) + b"\xff"*5)
        self.run_case(b="x\t1\t200000\t3e-10\trmvp_farmcpu\t9\n"
                               "y\t1\t590000\t1e-20\tfast3_qtn\t15\n", n_qtl=2)
        with (self.tmp / "master").open() as f:
            left, right = csv.DictReader(f, delimiter="\t")
        self.assertEqual((left["Rep_SNP"],left["Evidence_Tier"],left["End"]), ("x","Tier 1","300000"))
        self.assertEqual((right["Rep_SNP"],right["Evidence_Tier"],right["Start"]), ("y","Tier 3","490000"))
        self.assertEqual((left["CampB_Models"],right["CampB_Models"]), ("rmvp_farmcpu","fast3_qtn"))
        self.assertEqual((left["Parent_Start"],right["Parent_End"]), ("100000","690000"))
        self.assertEqual(left["Parent_Rep_SNP"],"y")
        self.assertEqual(left["Signal_Status"],"SPLIT_LOW_LD")
        with (self.tmp / "win").open() as f:
            w, = csv.DictReader(f, delimiter="\t")
        self.assertEqual((w["QTL_ID"],w["start"],w["end"]),(left["QTL_ID"],"100000","300000"))

    def test_direct_agreement_selects_rep_without_assigning_it_another_snps_p(self):
        # Inside one neighborhood, three leads agree at x while y has the smallest P.
        (self.tmp / "geno.bim").write_text("1 x 0 200000 A T\n1 y 0 250000 A G\n")
        a = GEMMA + GEMMA.replace("gemma_lmm", "emmax") + GEMMA.replace("gemma_lmm", "rmvp_mlm")
        b = "y\t1\t250000\t1e-30\tfast3_qtn\t28\n"
        q = self.run_case(a, b)
        self.assertEqual((q["Rep_SNP"], q["Evidence_Tier"]), ("x", "Tier 1"))
        self.assertEqual((q["Min_P_SNP"], q["Parent_Rep_SNP"]), ("y", "y"))
        self.assertEqual((float(q["Rep_P"]), float(q["Min_P"])), (1e-10, 1e-30))
        self.assertEqual((q["N_Linked_CampA_Bonf"], q["N_Linked_CampB"]), ("3", "0"))
        self.assertEqual(self.run_case("".join(reversed(a.splitlines(True))), b), q)

    def test_keep_parent_for_missing_ld_discordant_ld_bpea_and_fixed_regions(self):
        self.phenotypes(4)
        self.assertEqual(self.run_case()["Signal_Status"], "REVIEW_LD_DISAGREEMENT")
        self.phenotypes()
        bed = self.tmp / "geno.bed"
        # Both variants pass individual QC but their joint calls are invariant.
        x = bytes(2) + b"\x55"*2 + b"\xff"*6
        y = b"\x55"*2 + bytes(2) + b"\xff"*6
        bed.write_bytes(b"\x6c\x1b\x01" + x + y)
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\nx\t8\t0.2\t0.25\ny\t8\t0.2\t0.25\n")
        self.assertEqual(self.run_case()["Signal_Status"], "REVIEW_MISSING_LD")
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\nx\t10\t0\t0.25\ny\t20\t0\t0.5\n")
        bed.write_bytes(b"\x6c\x1b\x01" + b"\xfc"*10 + bytes(5) + b"\xff"*5)
        (self.tmp / "bpea").write_text("CHR\tSTART\tEND\n1\t275000\t510000\n")
        q = self.run_case(remmax=["--bpea", "bpea"])
        self.assertEqual(q["Signal_Status"], "REVIEW_BPEA")
        self.config["consensus"]["region_overrides"] = [
            dict(chrom=1, start=100000, end=690000, rep_snp="y", id="pinned")]
        q = self.run_case()
        self.assertEqual((q["Signal_Status"], q["QTL_ID"], q["Rep_SNP"], q["Rep_BP"]),
                         ("FIXED_OVERRIDE", "pinned", "y", "590000"))

    def test_nonadjacent_ld_bridge_and_duplicate_votes(self):
        # A distant tag z has the same genotype as x. y alone cannot cut x off from z.
        (self.tmp / "geno.bim").write_text("1 x 0 200000 A T\n1 y 0 400000 A G\n1 z 0 590000 C G\n")
        (self.tmp / "stats").write_text((self.tmp / "stats").read_text() + "z\t10\t0\t0.25\n")
        (self.tmp / "geno.bed").write_bytes(b"\x6c\x1b\x01" + b"\xfc"*10 + bytes(5) + b"\xff"*5 + b"\xfc"*10)
        b = "y\t1\t400000\t1e-22\tblink\t30\n" * 5 + "z\t1\t590000\t1e-8\trmvp_farmcpu\t7\n"
        q = self.run_case(b=b)
        self.assertEqual((q["Signal_Status"], q["Rep_SNP"]), ("KEEP_LINKED", "x"))
        self.assertEqual(q["N_CampB"], "2")
        # Missing PLINK comparisons cannot count as verified Tier 1 support.
        self.assertEqual((q["Evidence_Tier"], q["N_Linked_CampB"]), ("Tier 2", "0"))

    def test_clipped_neighbors_have_disjoint_windows_and_beds(self):
        (self.tmp / "geno.bim").write_text("1 x 0 200000 A T\n1 y 0 350001 A G\n")
        (self.tmp / "geno.bed").write_bytes(b"\x6c\x1b\x01" + b"\xfc"*10 + bytes(5) + b"\xff"*5)
        a = GEMMA + "y\t1\t350001\t1e-9\tgemma_lmm\t5\n"
        self.run_case(a=a, b="", n_qtl=2)
        with (self.tmp / "win").open() as f:
            left, right = csv.DictReader(f, delimiter="\t")
        self.assertEqual((left["end"], right["start"]), ("275000", "275001"))
        self.assertEqual([line.split("\t")[1:3] for line in (self.tmp / "intervals").read_text().splitlines()],
                         [["99999", "275000"], ["275000", "450001"]])

    def test_fast3_sensitivity_rebuilds_intervals_without_changing_the_main_result(self):
        fast = "y\t1\t590000\tNA\tfast3_qtn\t5\n"
        flags = ["--out-fast3-sensitivity", "compare"]
        full = self.run_case(b=fast)
        self.assertEqual(full, self.run_case(b=fast, remmax=flags))
        with (self.tmp / "compare").open() as f:
            row, = csv.DictReader(f, delimiter="\t")
        from workflow.scripts.stage08.sensitivity import read_sensitivity
        rows, summary = read_sensitivity(self.tmp/"compare", "T", [full])
        self.assertEqual((len(rows),summary["Fast3_Changed"]), (1,1))
        with self.assertRaises(ValueError):
            read_sensitivity(self.tmp/"compare", "T", [dict(full, Start="1")])
        control = self.run_case(b="")
        self.assertEqual(row["Change"], "CHANGED")
        self.assertEqual(row["End"], full["End"])
        self.assertEqual(row["Without_End"], control["End"])
        self.assertEqual(row["Without_Rep_SNP"], control["Rep_SNP"])
        self.run_case("", fast, remmax=flags)
        with (self.tmp / "compare").open() as f:
            row, = csv.DictReader(f, delimiter="\t")
        self.assertEqual((row["Change"], row["Without_QTL_ID"]), ("LOST", "NA"))
        self.run_case(remmax=flags)
        with (self.tmp / "compare").open() as f:
            row, = csv.DictReader(f, delimiter="\t")
        self.assertEqual((row["Change"], row["Fast3_QTN"]), ("UNCHANGED", "No"))

    def test_parallel_marker_lookup_matches_serial_and_rejects_duplicated_qc(self):
        self.run_case()
        outputs = ["master", "win", "intervals", "epi", "env", "hit.tsv"]
        expected = [(self.tmp / name).read_bytes() for name in outputs]
        self.run_case(remmax=["--threads", "2"])
        self.assertEqual(expected, [(self.tmp / name).read_bytes() for name in outputs])
        with (self.tmp / "stats").open("a") as fh:
            fh.write("x\t10\t0\t0.25\n")
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_case(remmax=["--threads", "2"])

    def test_remmax_fit_controls_evidence_even_with_a_small_p(self):
        flags = ("--remmax", "pairs", "--remmax-audit", "audit")
        hdr = ("SNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tP\tBH_FDR_FullSet\tSIG_BONF\tSIG_BH_FDR\t"
               "EXPLORATORY_1E8\tVARIANCE_FIT\n")
        disabled = self.run_case()
        self.assertEqual((disabled["REMMAX_Fit"], disabled["REMMAX_Epi_Hit"]), ("DISABLED", "NA"))
        for fit in ("NOT_CONVERGED", "UNVERIFIED", "CONVERGED"):
            call = "Yes" if fit == "CONVERGED" else "NA"
            (self.tmp / "pairs").write_text(hdr + "x\t1\t200000\ty\t1\t590000\t1e-15\t3e-15\t"
                                             f"{call}\t{call}\t{call}\t{fit}\n")
            (self.tmp / "audit").write_text(json.dumps(dict(model="remmax_aa", variance_fit=fit,
                                                            n_prefiltered_pairs=1)))
            q = self.run_case(remmax=flags)
            self.assertEqual((q["REMMAX_Fit"], q["REMMAX_Epi_Hit"], q["REMMAX_Exploratory_1e8"]),
                             (fit, call, call))
            self.assertEqual(q["Evidence_Tier"], disabled["Evidence_Tier"])
            self.assertEqual(len((self.tmp / "epi").read_text().splitlines()), 2 if call == "Yes" else 1)
        (self.tmp / "pairs").write_text(hdr)
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_case(remmax=flags)
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_case(remmax=flags[:2])

    def test_390kb_and_failed_ld_cannot_promote(self):
        q = self.run_case()
        self.assertEqual(q["Regional_Tier"], "Tier 1")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")
        self.assertEqual(q["N_Linked_CampB"], "0")
        self.assertIn("blink:NA", q["Model_Lead_r2"])
        self.assertEqual(q["Pass_StudyWide_Bonf"], "Yes")

    def test_anchor_cannot_move_a_distant_gene_into_a_wide_qtl(self):
        self.config["finemapping"]["conditional_anchors"] = [
            dict(chrom="1", start=10000000, end=10000500),
            dict(chrom="1", start=410000, end=410100)]
        q = self.run_case()
        with (self.tmp / "win").open() as f:
            windows = list(csv.DictReader(f, delimiter="\t"))
        self.assertTrue(any(int(w["start"]) <= 410000 <= int(w["end"]) for w in windows))
        self.assertTrue(all(int(q["Start"]) <= int(w["start"]) <= int(w["end"]) <= int(q["End"])
                            for w in windows))

    def test_phenotyped_ld_is_a_separate_sensitivity_estimate(self):
        self.phenotypes(n_missing=4)
        q = self.run_case()
        # 6 A1 homozygotes at both markers, 10 only at y, 20 at neither.
        self.assertIn("blink:0.25", q["Model_Lead_r2_Pheno"])
        self.assertIn("blink:36", q["Model_Lead_N_Pheno"])
        self.assertIn("blink:NA", q["Model_Lead_r2"])
        self.assertEqual(q["Evidence_Tier"], "Tier 2")

    def test_same_lead_and_lod_only_count_once(self):
        b = "x\t1\t200000\tNA\tblupmrllm\t8\n"
        q = self.run_case(b=b * 2)
        self.assertEqual(q["Evidence_Tier"], "Tier 1")
        self.assertEqual(q["N_Linked_CampB"], "1")
        self.assertEqual(q["CampA_Bonf_Models"], "gemma_lmm")

    def test_same_identifier_with_wrong_coordinate_is_unresolved(self):
        q = self.run_case(b=BLINK.replace("y\t", "x\t"))
        self.assertEqual(q["Evidence_Tier"], "Tier 2")
        self.assertEqual(q["N_Linked_CampB"], "0")

    def test_bonferroni_reference_is_primary_model_only(self):
        a = GEMMA.replace("1e-10", "1e-8") + GEMMA.replace("gemma_lmm", "emmax")
        q = self.run_case(a=a, b="")
        self.assertEqual(q["Pass_StudyWide_Bonf"], "No")
        self.assertEqual(float(q["Primary_Model_Min_P"]), 1e-8)
        self.assertEqual(q["N_Linked_CampA_Bonf"], "2")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")

    def test_three_single_locus_models_must_also_agree(self):
        a = GEMMA + GEMMA.replace("gemma_lmm", "emmax")
        third = GEMMA.replace("gemma_lmm", "rmvp_mlm").replace("1e-10", "2e-10")
        self.assertEqual(self.run_case(a=a + third, b="")["Evidence_Tier"], "Tier 1")
        q = self.run_case(a=a + third.replace("x\t1\t200000", "y\t1\t590000"), b="")
        self.assertEqual(q["N_CampA_Bonf"], "3")
        self.assertEqual(q["N_Linked_CampA_Bonf"], "2")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")

    def test_missing_representative_qc_blocks_tier1(self):
        (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n")
        q = self.run_case(b=BLINK.replace("y\t1\t590000", "x\t1\t200000"))
        self.assertIn("WARN_MissingVariantQC", q["QC_Flag"])
        self.assertEqual(q["Evidence_Tier"], "Tier 3")
        self.assertEqual(q["Lead_F_MISS"], "NA")

    def test_missing_primary_p_does_not_support_tier1(self):
        q = self.run_case(a=GEMMA.replace("1e-10", "NA"))
        self.assertEqual(q["Pass_StudyWide_Bonf"], "NA")
        self.assertEqual(q["N_CampA"], "0")
        self.assertEqual(q["Evidence_Tier"], "Tier 3")

    @unittest.skipUnless(PLINK, "needs PLINK 1.9")
    def test_fixed_representative_need_not_be_a_model_hit(self):
        self.config["runtime"]["host_plink"] = PLINK
        self.config["consensus"]["region_overrides"] = [
            dict(chrom=1, start=100000, end=690000, rep_snp="y", id="pinned")]
        # y is absent from the hits. It alone has perfect LD with z. w is an optional second anchor.
        marker = bytes(5) + b"\xff" * 5
        (self.tmp / "sub").write_text("Sample\tSubpop\n" + "".join(f"I{i}\tA\n" for i in range(40)))
        for third in (False, True):
            with self.subTest(third=third):
                bim = "1 x 0 200000 A T\n1 y 0 590000 A G\n2 z 0 200000 A G\n"
                (self.tmp / "geno.bim").write_text(bim + ("3 w 0 200000 A G\n" if third else ""))
                bed = b"\x6c\x1b\x01" + b"\xf0" * 10 + marker * 2
                (self.tmp / "geno.bed").write_bytes(bed + (b"\xf0" * 10 if third else b""))
                (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n" +
                    "".join(f"{s}\t20\t0\t0.5\n" for s in ("xyzw" if third else "xyz")))
                a = GEMMA + "z\t2\t200000\t1e-10\tgemma_lmm\t6\n"
                self.run_case(a=a + ("w\t3\t200000\t1e-10\tgemma_lmm\t6\n" if third else ""),
                              b="", n_qtl=3 if third else 2)
                with (self.tmp / "master").open() as f:
                    z = next(r for r in csv.DictReader(f, delimiter="\t") if r["Rep_SNP"] == "z")
                self.assertEqual(z["Max_InterChr_Anchor"], "y")
                subprocess.run([sys.executable, str(SCRIPT.with_name("interchr.py")),
                                "--config", "cfg", "--trait", "T", "--bfile", "geno", "--subpop", "sub",
                                "--pheno-tsv", "phe", "--master", "master", "--var-stats", "stats",
                                "--gwas", "a", "--out", "sup", "--out-subgroups", "groups"],
                               cwd=self.tmp, check=True)
                with (self.tmp / "sup").open() as f:
                    review = next(r for r in csv.DictReader(f, delimiter="\t") if r["Rep_SNP"] == "z")
                self.assertEqual((review["Reference"], review["Anchor"], float(review["Panel_r2"])),
                                 ("BONF", "y", 1.0))

    @unittest.skipUnless(PLINK, "needs PLINK 1.9")
    def test_real_ld_distinguishes_linked_and_unlinked_models(self):
        self.config["consensus"]["study_wide_n_traits"] = 40
        self.config["runtime"]["host_plink"] = PLINK
        (self.tmp / "tiny.map").write_text("1 x 0 200000\n1 y 0 590000\n")
        for linked, tier in ((True, "Tier 1"), (False, "Tier 2")):
            rows = []
            for i in range(40):
                allele1 = "A" if i % 2 else "T"
                allele2 = allele1 if linked else ("A" if i % 4 < 2 else "G")
                rows.append(f"F{i} I{i} 0 0 0 -9 {allele1} {allele1} {allele2} {allele2}\n")
            (self.tmp / "tiny.ped").write_text("".join(rows))
            subprocess.run([PLINK, "--file", "tiny", "--make-bed", "--out", "geno"],
                           check=True, cwd=self.tmp, stdout=subprocess.PIPE)
            (self.tmp / "stats").write_text("SNP\tN_HOM_MINOR\tF_MISS\tMAF\n"
                                            "x\t20\t0\t0.5\ny\t20\t0\t0.5\n")
            q = self.run_case(n_qtl=1 if linked else 2)
            self.assertEqual(q["Signal_Status"], "KEEP_LINKED" if linked else "SPLIT_LOW_LD")
            self.assertEqual(q["Evidence_Tier"], tier)
            self.assertEqual(q["N_Linked_CampB"], str(int(linked)))
            self.assertNotIn("NA", q["Model_Lead_r2"])

    def test_only_two_observed_homozygotes_cannot_enter_windows(self):
        self.phenotypes(8)
        q = self.run_case(b="")
        self.assertEqual(q["QC_Flag"], "WARN_LowHomMinorPheno")
        self.assertEqual(q["Evidence_Tier"], "Tier 3")
        self.assertEqual((q["N_Pheno"], q["N_Hom_Minor"], q["N_Hom_Minor_Pheno"]), ("32", "10", "2"))
        self.assertEqual(len((self.tmp / "win").read_text().splitlines()), 1)
        self.phenotypes(7)
        self.assertEqual(self.run_case(b="")["Evidence_Tier"], "Tier 2")

    def test_sparse_secondary_marker_cannot_support_or_extend(self):
        self.phenotypes(8)
        a = GEMMA.replace("x\t1\t200000", "y\t1\t590000")
        q = self.run_case(a=a, n_qtl=2, b="x\t1\t200000\tNA\tfast3_qtn\t6\n")
        self.assertEqual(q["Evidence_Tier"], "Tier 2")
        self.assertEqual((q["Start"], q["N_CampB"]), ("490000", "0"))
        self.assertIn("WARN_LowHomMinorPheno", (self.tmp / "hit.tsv").read_text())

    def test_ineligible_multilocus_evidence_is_audited(self):
        for model, p, stat, flag in (
            ("fast3_qtn", "0.999", "0.1", "LOW_OR_MISSING_LOD"),
            ("blupmrllm", "NA", "0.2", "LOW_OR_MISSING_LOD"),
            ("fast3_qtn", "200000", "6", "INVALID_P"),
            ("blink", "0.01", "NA", "P_ABOVE_THRESHOLD"),
            ("rmvp_farmcpu", "-1", "NA", "INVALID_P")
        ):
            with self.subTest(model=model, p=p):
                q = self.run_case(b=f"x\t1\t200000\t{p}\t{model}\t{stat}\n")
                self.assertEqual(q["Evidence_Tier"], "Tier 2")
                self.assertEqual(q["N_CampB"], "0")
                self.assertIn(flag, (self.tmp / "hit.tsv").read_text())

    def test_stage01_counts_and_sample_alignment_are_mandatory(self):
        (self.tmp / "phe").write_text("Taxa\tT\nI1\t1\nI0\t0\n")
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_case()
        self.phenotypes()
        stats = self.tmp / "stats"
        stats.write_text(stats.read_text().replace("x\t10", "x\t11"))
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_case()

    @unittest.skipUnless(shutil.which("snakemake"), "needs Snakemake")
    def test_rule_with_real_inputs_and_trait_restricted_qei(self):
        cfg = self.config
        cfg.pop("panel_dir")
        cfg["project_dir"] = str(ROOT)
        cfg["runtime"]["host_python"] = sys.executable
        cfg["traits"].update(gwas_traits=["T"], primary_trait="T", qei_traits=["E1","E2"], qei_target_trait="T")
        for name in cfg["models"]:
            cfg["models"][name] = name in ("gemma_lmm", "fast3_qtn", "fast3_qei")
        for name in ("output_dir", "log_dir", "benchmark_dir", "tmpdir"):
            cfg[name] = str(self.tmp / name)
        cfg["input"]["chrom_map"] = str(self.tmp / "map")
        Path(cfg["input"]["chrom_map"]).write_text("Chr1\t1\n")
        cfg["input"]["traits_table"] = "phe"
        cfg["prefix"] = "p"
        (self.tmp / "config").mkdir()
        (self.tmp / "config/config.yaml").write_text(yaml.safe_dump(cfg))
        out = Path(cfg["output_dir"])
        v = out / "Stage01_GenotypeQC"
        sig = out / "Stage04_SingleLocus_LMM/std"
        qei = out / "Stage06_QEI"
        fast3 = out / "traits/T/Stage05_MultiLocus_GWAS/fast3_qtn"
        for folder in (v / "03.variant_qc", sig, qei, fast3, out / "Stage02_Phenotype"):
            folder.mkdir(parents=True)
        for ext in ("bed", "bim", "fam"):
            shutil.copy(self.tmp / ("geno." + ext), v / ("p.final_clean." + ext))
        shutil.copy(self.tmp / "stats", v / "03.variant_qc/variant_qc_stats.tsv")
        shutil.copy(self.tmp / "qc", v / "qc_metrics.json")
        shutil.copy(self.tmp / "phe", out / "Stage02_Phenotype/traits.clean.tsv")
        (sig / "gemma_lmm.T.sig.tsv").write_text(HDR)
        (fast3 / "fast3_qtn.sig.tsv").write_text(HDR + "x\t1\t200000\tNA\tfast3_qtn\t4\n")
        (fast3 / "fast3_qtn.withheld.tsv").write_text("SNP\tMODEL\tLOD\tReason\n")
        (fast3 / "fast3_qtn_audit.json").write_text(json.dumps(dict(
            model="fast3_qtn", fit_notes=[], result_status="TABLE", evidence="ELIGIBLE",
            min_lod=4, n_sig=1, n_withheld_lod=0)))
        (qei / "qei_hits.tsv").write_text("SNP\tCHR\tBP\tCLASS\tTarget_Trait\tQEI_Supported\tP\tSTAT\tSIGNIFICANCE\n"
                                           "x\t1\t200000\tQEI_Sheet\tT\tYes\t0.001\t8\t**\n")
        folder = out / "traits/T/no_bpea/Stage08_Consensus"
        # Isolate this QEI compatibility rule from the quantitative-trait CLI.
        fixture = self.tmp / "Snakefile"
        rules = ROOT / "workflow/rules"
        fixture.write_text(f'configfile: "config/config.yaml"\ninclude: "{rules}/common.smk"\n'
                           f'include: "{rules}/stage08_consensus_intervals.smk"\n')
        cmd = ["snakemake", "--scheduler", "greedy", "-s", str(fixture), str(folder / "Master_QTL_Consensus.tsv"),
               "--cores", "1", "--allowed-rules", "s08_build_qtl_consensus"]
        res = subprocess.run(cmd, cwd=self.tmp, text=True, capture_output=True, timeout=60)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        with (folder / "Master_QTL_Consensus.tsv").open() as fh:
            row, = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual((row["QEI_Hit"], row["Evidence_Tier"]), ("Yes", "Tier 3"))
        self.assertTrue((folder / "Candidate_Hit_QC.tsv").is_file())
