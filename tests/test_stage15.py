"""Run the public plotting command and check its exported data and figures."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

from gwas import ROOT


class Stage15(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.run = self.root/"runs/field"
        self.out = self.root/"plates"

    def cli(self, *args, ok=True):
        cmd = [sys.executable, ROOT/"gwas.py", "step", "field", "15", "--source-run", self.run,
               "--out-dir", self.out, *args]
        result = subprocess.run(cmd, cwd=self.root, text=True, capture_output=True)
        if ok:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result.stdout + result.stderr

    def test_stage15_is_independent_and_rejects_an_existing_destination(self):
        self.out.mkdir()
        sentinel = self.out/"file"
        sentinel.write_text("keep")
        self.assertIn("exists", self.cli(ok=False))
        self.assertEqual(sentinel.read_text(), "keep")
        self.assertFalse(self.run.exists())

    def test_select_columns_by_position_or_name_without_a_legacy_trait_list(self):
        from workflow.scripts.stage15.options import select_traits
        names = ["Winter", "Spring_22", "Spring", "Summer", "ALL"]
        self.assertEqual(select_traits("2-3,Winter", names), ["Spring_22", "Spring", "Winter"])
        self.assertEqual(select_traits(None, names), names)
        self.assertEqual(select_traits(["ALL"], names), ["ALL"])
        for spec in ("0", "2-1", "6", "Spring,3", "none", "1,,2"):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                select_traits(spec, names)


    def test_publication_choices_keep_local_site_separate_from_batch(self):
        from workflow.scripts.stage15.options import choices
        keys = ["Mass", "Set", "Stage"]
        enabled = ["gemma_lmm", "rmvp_mlm"]
        chosen = choices(dict(traits="2-3", plots="manhattan,locus", tiers="1,3",
                              loci="Set:Chr2:12345:75", tier_label_mins="0,2,4",
                              formats="pdf", y_break=11), keys, enabled)
        self.assertEqual(chosen.traits, ["Set", "Stage"])
        self.assertEqual(chosen.tiers, [1, 3])
        self.assertEqual(chosen.loci, [("Set", 2, 12345, 75)])
        self.assertEqual(chosen.compare_models, enabled)
        self.assertEqual(chosen.mins, (0, 2, 4, 7))
        self.assertEqual(chosen.formats, ["pdf"])
        for bad in [dict(xx=1), dict(loci="Set:Chr1:0"), dict(traits="Mass", loci="Set:Chr1:4"),
                    dict(model="emmax"), dict(tiers=[1, 2, 4]), dict(max_labels=-2),
                    dict(dpi=0), dict(y_break="nan"), dict(plots="unknown"), dict(formats="psd")]:
            with self.assertRaises(ValueError):
                choices(bad, keys, enabled)

    def source_config(self, version="4.4.0"):
        cfg = yaml.safe_load((ROOT/"config/config.yaml").read_text())
        cfg.update(project_dir=str(self.root.resolve()), output_dir=str(self.run.resolve()/"output"),
                   pipeline_version=version, candidate_plan=None,
                   env_versions_file=str(self.run.resolve()/"Stage00/env_versions.json"))
        cfg["traits"]["gwas_traits"] = ["A", "A2"]
        path = self.run/"config/config.yaml"
        path.parent.mkdir(parents=True)
        path.write_text(yaml.safe_dump(cfg))
        return path

    def test_plot_python_wrapper_switches_only_once(self):
        import hashlib
        import json
        import shlex
        import shutil
        from workflow.models import VERSION

        # The wrapper hands off to Python, whose sys.executable is not the wrapper.
        shutil.copy2(ROOT/"gwas.py", self.root/"gwas.py")
        (self.root/"workflow").symlink_to(ROOT/"workflow", target_is_directory=True)
        launcher = self.root/"plot-python"
        launcher.write_text("#!/bin/sh\necho call >> calls\n[ $(wc -l < calls) -lt 3 ] || exit 73\n"
                            + "exec " + shlex.quote(sys.executable) + ' "$@"\n')
        launcher.chmod(0o700)
        path = self.source_config(VERSION)
        cfg = yaml.safe_load(path.read_bytes())
        cfg["runtime"]["plot_python"] = str(launcher.resolve())
        path.write_text(yaml.safe_dump(cfg))
        record = Path(cfg["env_versions_file"])
        record.parent.mkdir()
        record.write_text(json.dumps(dict(status="PASS", use_bpea=cfg["models"]["bpea"],
                                          config_sha256=hashlib.sha256(path.read_bytes()).hexdigest())))
        cmd = [sys.executable, "gwas.py", "step", "field", "15", "--local", "1", "--dry-run"]

        def run(*extra):
            return subprocess.run([*cmd, *extra], cwd=self.root, capture_output=True, text=True, timeout=20)

        # An invalid trait deliberately stops after the handoff and before reading any data.
        calls = self.root/"calls"
        self.assertEqual(run("--list-traits").returncode, 0)
        self.assertIn("Unknown trait: Missing", run("--source-run", self.run, "--traits", "Missing").stderr)
        self.assertFalse(calls.exists())
        result = run("--traits", "Missing")
        self.assertEqual(calls.read_text().splitlines(), ["call"])
        self.assertIn("Unknown trait: Missing", result.stderr)
        self.assertFalse((self.root/"figures").exists())

    def test_compatible_source_must_have_its_own_passing_preflight(self):
        cfg = self.source_config()
        old = cfg.read_bytes()
        self.assertIn("Stage00", self.cli("--list-traits", ok=False))
        self.assertFalse(self.out.exists())
        self.assertEqual(cfg.read_bytes(), old)
        cfg.write_text(cfg.read_text().replace("4.4.0", "4.3.0"))
        self.assertIn("version", self.cli("--dry-run", ok=False))
        self.assertFalse(self.out.exists())

    def test_align_each_pheno_to_fam_and_sidecar_even_with_matching_n(self):
        from workflow.scripts.stage15.source import phenotype_values
        phe = self.root/"Stage02_Phenotype"
        split = phe/"traits_by_name"
        split.mkdir(parents=True)
        samples = ["001", "NA", "B", "Z"]
        (phe/"traits.clean.tsv").write_text("Taxa\tA2\n001\t-9\nNA\t3\nB\tNA\nZ\t0\n")
        side = split/"trait.A2.txt"
        side.write_text("001\t-9\nNA\t3\nB\tNA\nZ\t0\n")
        valid = {"A2": {"n_valid": 3}}
        vals = phenotype_values(phe, samples, valid)
        self.assertEqual(vals["A2"].dropna().tolist(), [-9, 3, 0])
        with self.assertRaisesRegex(ValueError, "order"):
            phenotype_values(phe, samples[::-1], valid)
        side.write_text("001\t3\nNA\t-9\nB\tNA\nZ\t0\n")
        with self.assertRaisesRegex(ValueError, "A2"):
            phenotype_values(phe, samples, valid)


    def test_bed_decode_preserves_allele_orientation_missing_and_padding(self):
        import numpy as np
        from workflow.scripts.stage15.genome import Panel, paired_ld
        prefix = self.root/"panel"
        prefix.with_suffix(".bim").write_text("1 a 0 28 G T\n1 b 0 270 C A\n1 c 0 271 T A\n")
        # PLINK codes in sample order, 00 = A1/A1, 01 = missing, 10 = heterozygote.
        prefix.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 0b11100100, 3, 0b00100111, 0, 0, 0]))
        panel = Panel(prefix, 5, 3)
        geno = panel.dosages([1, 0, 2])
        np.testing.assert_allclose(geno[1], [2, np.nan, 1, 0, 0], equal_nan=True)
        ld, n = paired_ld(geno[1], geno)
        np.testing.assert_allclose(ld, [1, 1, np.nan], equal_nan=True)
        np.testing.assert_array_equal(n, [4, 4, 4])
        with self.assertRaises(ValueError):
            Panel(prefix, 5, 4)

    def test_scan_aligns_unordered_rows_and_checks_identity_alleles_and_p(self):
        import numpy as np
        from workflow.scripts.stage15.genome import Panel, read_scan
        prefix = self.root/"panel"
        prefix.with_suffix(".bim").write_text("1 a 0 28 G T\n1 b 0 270 C A\n1 c 0 271 T A\n")
        panel = Panel(prefix, 5, 3)
        file = self.root/"trait.tsv"
        header = "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n"
        model = "rmvp_mlm"
        rows = "c\t1\t271\tT\tA\t1\t0.5\t1.23e-21\t2\trmvp_mlm\na\t1\t28\tG\tT\t-1\t1\t0.8\t-1\trmvp_mlm\n"
        file.write_text(header+rows)
        scan = read_scan(file, model, panel)
        np.testing.assert_array_equal(scan.p, [0.8, np.nan, 1.23e-21])
        self.assertEqual(scan.top, 2)
        self.assertEqual(scan.beta[0], -1)
        import warnings
        with warnings.catch_warnings():
            warnings.filterwarnings("error", message=".*float_precision.*deprecated.*")
            file.write_text(header+rows.replace("1.23e-21","1.2345678901234567e-221"))
            self.assertEqual(read_scan(file, model, panel).p[2],float("1.2345678901234567e-221"))
        for wrong in (rows.replace("1.23e-21", "0"), rows.replace("G\tT", "T\tG"),
                      rows+rows, rows.replace("271", "270"), rows.replace("rmvp_mlm", "emmax")):
            file.write_text(header+wrong)
            with self.assertRaises(ValueError):
                read_scan(file, model, panel)


    def test_annotation_is_optional_and_category_filter_does_not_invent_known_hits(self):
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.options import choices
        catalog = self.root/"known.tsv"
        catalog.write_text("MSUID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\n"
                           "A\tRice1\tHeight\t2\t40100\t40400\nB\tRice2\tHeading\t2\t42000\t43000\n")
        meta = self.root/"meta.tsv"
        meta.write_text("Trait\tCategory\tDirection\nZ\tHeading\tlower\n")
        opts = choices(dict(known_genes=catalog, trait_meta=meta), ["Z", "A"], ["gemma_lmm"])
        data = Atlas(opts, ["x", "y"], {"x": "U", "y": "V"})
        q = dict(CHR=2, Start=20, End=500, Trait="Z")
        self.assertEqual([r["MSUID"] for r in data.near(q)], ["A", "B"])
        self.assertEqual(data.symbols(q, 41000), ("Rice2", "Rice2; Rice1"))
        self.assertEqual(data.direction("Z"), "lower")
        self.assertEqual(data.direction("A"), "increasing")
        self.assertEqual(data.samples.loc["x", "Subpop"], "U")
        self.assertFalse(data.has_subspecies)
        self.assertEqual(data.near(q, flank=0), [])

    def test_peaks_use_full_model_p_and_never_substitute_rep_or_outside_markers(self):
        import numpy as np
        from workflow.scripts.stage15.genome import Panel, Scan
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.peaks import overlay
        from workflow.scripts.stage15.options import choices
        prefix = self.root/"panel"
        prefix.with_suffix(".bim").write_text("1 a 0 1000 A C\n1 b 0 1010 G A\n1 c 0 60000 T A\n")
        panel = Panel(prefix, 5, 3)
        opt = choices({}, ["Z"], ["gemma_lmm"])
        data = Atlas(opt, ["x"], {"x": "U"})
        q = dict(Trait="Z", QTL_ID="q", CHR=1, Start=1000, End=1004, Rep_SNP="a", Rep_BP=1000,
                 Evidence_Tier="Tier 1", QC_Flag="PASS", Min_P="3e-10", N_CampA=2, N_CampB=1)
        q2 = dict(q, QTL_ID="q2", Rep_SNP="c", Rep_BP=60000, Start=60000, End=60030,
                  Evidence_Tier="Tier 3", QC_Flag="WARN_LowHomMinor")
        scan = Scan(np.array([2e-8, 1e-9, np.nan]), None, None, 1)
        peaks, _ = overlay([q, q2], opt, data, "gemma_lmm", panel, scan)
        self.assertEqual(peaks[0]["Model_Peak_SNP"], "b")
        self.assertEqual(peaks[0]["Rep_SNP"], "a")
        self.assertEqual(peaks[0]["n_SNPs_1e5"], 2)
        self.assertEqual(peaks[1]["Status"], "NO_MARKER")
        self.assertEqual(peaks[1]["Plot_Tier_Key"], "Tier 3")
        # The display flank must not cross a cut into the neighboring signal.
        split = dict(q, Signal_Count="2", Signal_Index="1", Rep_P="2e-8", Min_P_SNP="a")
        peaks, _ = overlay([split], opt, data, "gemma_lmm", panel, scan)
        self.assertEqual(peaks[0]["Model_Peak_SNP"], "a")
        self.assertEqual((peaks[0]["Rep_P"], peaks[0]["Min_P_SNP"]), ("2e-8", "a"))

    def test_thresholds_and_points_use_same_broken_scale(self):
        from workflow.scripts.stage15.peaks import Scale
        self.assertIsNone(Scale(10, "auto", 7.91).split)
        self.assertIsNone(Scale(35, "off", 7.91).split)
        scale = Scale(30.3, "auto", 7.91)
        self.assertEqual(scale.split, 11)
        self.assertEqual(scale(7.91), 7.91)
        self.assertLess(scale(11), scale(11.001))
        self.assertLess(scale(12), scale(30.3))
        self.assertGreater(scale.limit, scale(30.3))


    def test_dense_plot_files_and_number_keys_keep_the_right_peaks(self):
        from workflow.scripts.stage15.manhattan import single
        from workflow.scripts.stage15.peaks import Track
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.options import choices
        import numpy as np
        opts = choices(dict(label_style="number", dpi=90, formats="pdf,png,svg"), ["Mass"], ["gemma_lmm"])
        data = Atlas(opts, ["x"], {"x":"A"})
        peaks = [dict(Plot_Tier_Key="Tier 1", Status="OK", Model_Peak_GX=5000000, Model_Peak_BP=5000000,
                      CHR=1, Model_Peak_mlogP=30., QTL_ID="Region1", Matched_Known_Gene="A",
                      All_Known_Genes_50kb="A", Model_Peak_SNP="m1")]
        track = Track("Mass", "gemma_lmm", peaks, np.array([5e6]), np.array([30.]),
                      np.array([4]), 1.01, "PASS", 1)
        single(track, dict(bonf_p=1e-8, p_eff=1e-7), data, self.out)
        self.assertIn("Region1", next(self.out.rglob("*.tsv")).read_text())
        self.assertTrue(next(self.out.rglob("*.pdf")).read_bytes().startswith(b"%PDF"))
        self.assertTrue(next(self.out.rglob("*.png")).read_bytes().startswith(b"\x89PNG"))
        self.assertIn("GEMMA Exact LMM", next(self.out.rglob("*.svg")).read_text())


    def test_correlations_use_pairwise_n_and_leave_unestimable_cells_empty(self):
        from workflow.scripts.stage15.population import correlations
        import pandas as pd
        import numpy as np
        data = pd.DataFrame({"A":[1, 2, 4, np.nan], "B":[np.nan, 4, 2, 9], "C":[0, 0, 0, 0]})
        r, n = correlations(data)
        self.assertEqual(n.loc["A","B"], 2)
        self.assertAlmostEqual(r.loc["A","B"], -1.)
        self.assertTrue(np.isnan(r.loc["A","C"]))
        self.assertEqual(n.loc["C","C"], 4)

    def test_shared_regions_use_running_end_and_only_planned_traits(self):
        from workflow.scripts.stage15.population import shared_regions
        def row(t, c, start, end, p):
            return dict(Trait=t, CHR=c, QTL_ID=t+str(start), Start=start, End=end, Min_P=p,
                        Evidence_Tier="Tier 2", Rep_SNP=f"{c}_{start}", Rep_BP=start)
        q = [row("A", 1, 2, 500000, .03), row("A", 1, 3, 5, .08),
             row("B", 1, 600000, 600010, .02), row("C", 1, 700011, 800000, .001),
             row("D", 2, 10, 800000, .001)]
        regions = shared_regions(q, lambda x: "family")
        self.assertEqual(len(regions), 1)
        self.assertEqual(regions[0]["Anchor_SNP"], "1_600000")
        self.assertEqual(regions[0]["N_Trait_Families"], 1)
        self.assertEqual(regions[0]["N_Traits"], 2)
        self.assertEqual(shared_regions(q[:2], str), [])


    def test_generic_scores_use_original_cv_and_allow_no_strata(self):
        import pandas as pd
        from workflow.scripts.downstream.pyramiding import allele_frequencies, score_tables
        people = [f"id{i}" for i in range(60)]
        g = pd.DataFrame({"s":[0, 2]*30}, index=people)
        meta = pd.DataFrame({"Taxa":people, "亚种":"", "Z编号":people, "品种名":people})
        ph = pd.DataFrame({"Taxa":people, "Weight":[2, 0]*30})
        q = [dict(Trait="Weight", QTL_ID="w", Rep_SNP="s", CHR=1, Rep_BP=12, Min_P=.0001)]
        mapping = {"s": ("s", "A")}
        self.assertEqual(allele_frequencies(q, [], [], meta, g, mapping)[1], [])
        _, _, parents, audit, panels = score_tables(q, ph, meta, g, mapping, [("Weight","W",-1)], 89, 1)
        self.assertEqual(parents[0]["Phenotype_Value"], "0.000")
        self.assertEqual(audit[0]["CV5_Signed_R2"], "1.0000")
        self.assertIn("Weight", panels)


    def test_locus_selection_custom_shared_windows_and_gene_annotation(self):
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.local_data import gene_models, select_lead
        import numpy as np
        opts = choices(dict(loci="Chr1:1301:100"), ["One", "Two"], ["gemma_lmm"])
        self.assertEqual(opts.loci, [("One", 1, 1301, 100), ("Two", 1, 1301, 100)])
        self.assertEqual(select_lead(np.array([20, 60100]), np.array([0.3, 1e-9]), 20), 0)
        self.assertEqual(select_lead(np.array([20, 60100]), np.array([np.nan, 1e-9]), 20), 1)
        self.assertIsNone(select_lead(np.array([20]), np.array([np.nan]), 20))
        gff = self.root/"genes.gff3"
        gff.write_text("Chr1\tmsu\tgene\t10\t200\t.\t-\t.\tID=Gene;Note=a%20gene\n"
                       "Chr1\tmsu\tmRNA\t10\t200\t.\t-\t.\tID=T;Parent=Gene\n"
                       "Chr1\tmsu\texon\t40\t80\t.\t-\t.\tParent=T\n")
        genes = gene_models(gff, [(1, 30, 300)])
        self.assertEqual(genes["Gene"]["exons"], [(40, 80)])
        self.assertEqual(genes["Gene"]["Note"], "a gene")

    def test_supplement_keeps_ids_as_text_and_protects_excel_formulas(self):
        from workflow.scripts.stage15.workbook import workbook
        from openpyxl import load_workbook
        file = self.root/"summary.xlsx"
        rows = [{"Taxa":"00073", "Name":"=1+1", "P":"1e-12"}]
        workbook(file, [("Samples", ["Taxa", "Name", "P"], rows), ("None", ["N"], [])])
        wb = load_workbook(file)
        self.assertEqual(wb["Samples"]["A2"].value, "00073")
        self.assertEqual(wb["Samples"]["B2"].data_type, "s")
        self.assertAlmostEqual(wb["Samples"]["C2"].value, 1.e-12)
        self.assertEqual(wb["None"].max_row, 1)
        wb.close()


    def test_tied_or_sparse_homozygotes_never_duplicate_high_low(self):
        from workflow.scripts.stage15.locus import genotypes, extremes
        import numpy as np
        import pandas as pd
        samples = ["s"+str(i) for i in range(8)]
        meta = pd.DataFrame({"Subpop":"G", "Subspecies":"I"}, index=pd.Index(samples, name="Taxa"))
        y = pd.Series([1, 2, 1, 2, 2, 8, 6, np.nan], index=samples)
        geno = genotypes(meta, y, np.array([2, 0, 0, 2, 0, 1, np.nan, 2]), "C", "T")
        rows = extremes(geno)
        self.assertEqual(len({r["Taxa"] for r in rows}), len(rows))
        self.assertTrue(all(r["Lead_GT"] in ("C/C", "T/T") for r in rows))
        self.assertFalse({"s5", "s6", "s7"} & {r["Taxa"] for r in rows})
        self.assertEqual(geno.iloc[0]["Lead_GT"], "C/C")


    def test_audit_counts_come_from_the_winning_model_only(self):
        from workflow.scripts.stage15.audit import peak_audit
        base = dict(Trait="A", Evidence_Tier="Tier 1", QTL_ID="q", Model_Peak_SNP="X", Model="m1",
                    Status="OK", Model_Peak_mlogP=6., n_SNPs_1e5=32)
        other = dict(base, Model="m2", Model_Peak_SNP="Y", Model_Peak_mlogP=7., n_SNPs_1e5=11)
        rows = peak_audit([dict(Trait="A", QTL_ID="q")], [base, other])
        self.assertEqual(rows[0]["Best_LMM"], "m2")
        self.assertEqual(rows[0]["Best_LMM_n_SNPs_1e5"], 11)
        self.assertEqual(rows[0]["Best_LMM_Peak"], "Y")


    def test_marker_contrasts_reject_aliasing_and_dont_count_missing_as_zero(self):
        import numpy as np
        from workflow.scripts.stage15.combinations import fit_effect, stack_count
        x = np.array([0, 2, 2, 0, 1, 0, 2, np.nan])
        count = stack_count(np.array([x, x]), [2, 0])
        np.testing.assert_equal(count, [1, 1, 1, 1, 0, 1, 1, np.nan])
        y = np.array([2, 5, 4, 1, 3, 2, 4, 3])
        self.assertEqual(fit_effect(y, x, [x])["Status"], "ALIASED")
        record = fit_effect(y, x, [])
        self.assertAlmostEqual(record["Beta"], 4/3)
        self.assertEqual(record["N"], 7)
        self.assertLess(record["Lower95"], record["Beta"])
        self.assertGreater(record["Upper95"], record["Beta"])


    def test_manifest_preserves_the_full_family_when_plotting_one_trait(self):
        from workflow.scripts.stage15.report import scope_text
        rows = [dict(Trait="First", Stage08_N_Traits=12, Planned_Traits=3, Included_Traits=3,
                     M_Planned=45, M_Batch=45, Correction_Scope="COMPLETE", SuSiE_Input="matched")]
        text = scope_text(rows, 1)
        self.assertIn("本次选用 1 列", text)
        self.assertIn("Stage08 校正范围 12 个性状", text)
        self.assertIn("3/3", text)
        self.assertIn("M_Planned=45", text)
        rows[0].update(M_Planned="NA", Correction_Scope="BATCH_ONLY")
        self.assertIn("BATCH_ONLY", scope_text(rows, 1))


    def test_optional_metadata_belongs_to_the_current_fixed_panel(self):
        from workflow.scripts.stage15.command import panel_defaults
        resources = self.root/"reference"
        annotation = resources/"annotation"
        annotation.mkdir(parents=True)
        samples = annotation/"samples.tsv"
        samples.touch()
        self.assertEqual(panel_defaults({}), {})
        self.assertEqual(panel_defaults(dict(panel_dir=str(resources/"demo"))), {})
        self.assertEqual(panel_defaults(dict(panel_dir=str(resources/"panel"))), {"sample_info":samples})
        self.assertEqual(panel_defaults(dict(panel_dir=str(self.root/"runs/panel"))), {})

    def test_invalid_plot_values_are_rejected_before_work_starts(self):
        from workflow.scripts.stage15.options import choices
        for bad in [dict(window_kb=0), dict(loci=["A:Chr1:500000000"]),
                    dict(grid_cols=-1), dict(pin_labels=","), dict(traits=[]), dict(threads=0)]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                choices(bad, ["A"], ["gemma_lmm"])


    def test_all_loci_honors_the_requested_tiers_including_exploratory(self):
        from workflow.scripts.stage15.local_data import LocusTarget, target_loci
        from workflow.scripts.stage15.options import choices
        opts = choices(dict(all_loci=True, tiers=[3]), ["Height"], ["gemma_lmm"])
        peak = dict(CHR=3, QTL_ID="region", Evidence_Tier="Tier 3", Plot_Tier_Key="Tier 3",
                    Status="OK", QC_Flag="PASS", Model_Peak_mlogP=7.2,
                    Model_Peak_BP=123456, Model_Peak_SNP="S1")
        self.assertEqual(target_loci("Height", [peak], opts), [LocusTarget(3, 123456, 150, "region", "Tier 3", "S1")])

    def test_nearby_local_peak_does_not_change_the_consensus_model_peak(self):
        from workflow.scripts.stage15.local_data import LocusTarget
        from workflow.scripts.stage15.options import choices
        import numpy as np
        data = (np.array(["S1", "S2", "S3"]), np.array([120000, 151000, 201000]),
                np.array([.01, .0008, 1e-10]))
        target = LocusTarget(1, 120000, 150, "region", "Tier 3", "S1")
        self.assertEqual(target.peaks(*data, "local"), (1, 1, 0))
        self.assertEqual(target.peaks(*data, "model"), (0, 1, 0))
        custom = LocusTarget(1, 120000, 150, "region", "Tier 3")
        self.assertEqual(custom.peaks(*data, "model"), (1, 1, None))
        with self.assertRaises(ValueError):
            target.peaks(np.array(["other", "S2", "S3"]), *data[1:], "model")
        self.assertEqual(choices({}, ["A"], ["gemma_lmm"]).locus_anchor, "local")
        with self.assertRaises(ValueError):
            choices(dict(locus_anchor="bad"), ["A"], ["gemma_lmm"])

    def test_one_trait_selection_does_not_change_cv_seed(self):
        import pandas as pd
        from workflow.scripts.downstream.pyramiding import score_tables
        ids = [f"s{i}" for i in range(80)]
        meta = pd.DataFrame({"Taxa": ids, "亚种":"", "Z编号":"", "品种名":""})
        phen = pd.DataFrame({"Taxa":ids, "width":[(i%7)+(i%2) for i in range(80)], "mass":range(80)})
        calls = pd.DataFrame({"s":[0, 2]*40}, index=ids)
        targets = [("mass", "M", 1), ("width", "W", 1)]
        qtls = [dict(Trait="width", QTL_ID="q", Rep_SNP="s", CHR=1, Rep_BP=12, Min_P=.001)]
        def run(selection, workers):
            return score_tables(qtls, phen, meta, calls, {"s": ("s", "A")}, selection,
                                20, workers, ["mass", "width"])[3][-1]
        full = run(targets, 1)
        self.assertEqual(full["CV5_Status"], "OK")
        self.assertEqual(full, run(targets[1:], 3))


    def test_marker_plan_uses_only_available_pcs_and_independent_q_columns(self):
        from types import SimpleNamespace
        from workflow.scripts.stage15.combinations import population_coordinates
        b = SimpleNamespace(panel=self.root, samples=["001", "a2"])
        folder = self.root/"Stage03_StructureLD"
        (folder/"covariates").mkdir(parents=True)
        (folder/"admixture").mkdir()
        (folder/"covariates/pca_covariates.tsv").write_text("FID\tIID\tPC1\na\ta2\t.4\n1\t001\t.7\n")
        (folder/"admixture/sample_subpop.tsv").write_text("Sample\tQ1\tQ2\n001\t.1\t.9\na2\t.4\t.6\n")
        axes, pc, q = population_coordinates(b)
        self.assertEqual((pc, q), (1, 1))
        self.assertEqual(list(axes[0]), [.7, .4])
        self.assertEqual(list(axes[1]), [.1, .4])


    def test_large_grid_keeps_last_trait_and_ranks_by_evidence(self):
        from types import SimpleNamespace
        import numpy as np
        from workflow.scripts.stage15.manhattan import grids
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.peaks import Track
        traits = [f"Field_{i:02d}" for i in range(1, 42)]
        opts = choices(dict(formats="svg", dpi=50), traits, ["gemma_lmm"])
        batch = SimpleNamespace(qc={"bonf_p": 1e-8, "p_eff": 1e-7})
        tracks = []
        for i, t in enumerate(traits):
            tracks.append(Track(t, "gemma_lmm", [], np.array([5e6]), np.array([4.0+i/10]),
                                np.array([0]), 1., "PASS", 1))
        grids(tracks, batch, opts, self.out)
        pages = sorted(self.out.rglob("Grid_*.svg"))
        self.assertEqual(len(pages), 4)
        self.assertIn(traits[-1], pages[-1].read_text())
        top = next(self.out.rglob("Summary_Top12_*.svg")).read_text()
        self.assertTrue(all((t in top) == (i >= 29) for i, t in enumerate(traits)))

    def test_damaged_plot_yaml_stops_with_a_specific_message(self):
        config = self.root/"plot.yaml"
        for content in ["known_genes: [bad]", "threads: -1\n2: true", "1: bad\nplots: true"]:
            config.write_text(content)
            result = self.cli("--config", config, ok=False)
            self.assertNotIn("Traceback", result)
            self.assertIn("plot configuration", result)

    def test_reject_writing_anywhere_in_input_or_shared_reference(self):
        from workflow.scripts.stage15.command import validate_destination
        panel = self.root/"ref/panel"
        for path in (panel/"new", self.run/"output/other", self.root/"ref/annotation/new"):
            with self.assertRaises(ValueError):
                validate_destination(path, self.run, panel)
        validate_destination(self.root/"figures/plates", self.run, panel)

    def test_gene_labels_in_the_master_must_match_delivered_rankings(self):
        from workflow.scripts.stage15.source import verify_gene_labels
        genes = [dict(QTL_ID="A", Known_Symbol="-", Gene_ID="G", Evidence_Dimensions_Met="2", Max_PIP="0.1")]
        rows = [dict(QTL_ID="A", Evidence_Tier="Tier 1", Top_Prioritized_Genes="G [2*/PIP=0.1]"),
                dict(QTL_ID="B", Evidence_Tier="Tier 3", Top_Prioritized_Genes="Tier3_NotFinemapped")]
        verify_gene_labels(rows, genes)
        genes[0]["Gene_ID"] = "H"
        with self.assertRaisesRegex(ValueError, "prioritized"):
            verify_gene_labels(rows, genes)

    def test_examples_parse_with_the_current_batch_and_no_legacy_files(self):
        from argparse import Namespace
        from workflow.scripts.stage15.command import settings
        from workflow.scripts.stage15.options import choices, MODULES
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.combinations import plans
        raw = settings(Namespace(plot_config=ROOT/"config/plots.yaml", plot_formats="pdf"))
        raw.update(trait_meta=ROOT/"examples/trait_meta.tsv", marker_plan=ROOT/"examples/marker_plan.tsv")
        opts = choices(raw, ["Height","GrainWeight"], ["gemma_lmm"])
        self.assertEqual(opts.plots, list(MODULES))
        self.assertEqual(opts.formats, ["pdf"])
        self.assertEqual(Atlas(opts, ["M"], {"M":"G"}).direction("Height"), "increasing")
        self.assertEqual(len(plans(opts)), 2)

    def test_matrix_with_trait_named_trait_has_unambiguous_header(self):
        import warnings
        import pandas as pd
        from types import SimpleNamespace
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.population import phenotype_matrix
        frame = pd.DataFrame({"Trait":[1,2,3], "Trait_ID":[5,6,8]})
        options = choices(dict(formats="png", dpi=80), frame.columns.tolist(), ["gemma_lmm"])
        with warnings.catch_warnings():
            warnings.simplefilter("error", PendingDeprecationWarning)
            phenotype_matrix(SimpleNamespace(values=frame), options, self.out)
        for file in self.out.glob("*.tsv"):
            fields = file.read_text().splitlines()[0].split("\t")
            self.assertEqual(len(fields), len(set(fields)))
            self.assertEqual(fields[1:], list(frame))

    def test_conditional_figure_handles_unavailable_tests(self):
        import warnings
        from types import SimpleNamespace
        from workflow.scripts.stage15.audit import conditional
        from workflow.scripts.stage15.options import choices
        opts = choices(dict(formats="svg", dpi=80), ["Stem"], ["gemma_lmm"])
        pair = dict(QTL_ID="QTL_One", Gene_ID="GeneAlpha", Other="GeneBeta",
                    Model="shared", P="NA", Status="INSUFFICIENT_DATA")
        evidence = SimpleNamespace(trait="Stem", pairs=[pair], pair_fields=list(pair))
        with warnings.catch_warnings():
            warnings.simplefilter("error", PendingDeprecationWarning)
            conditional(evidence, {"QTL_One"}, opts, self.out)
        image = (self.out/"Conditional_01.svg").read_text()
        self.assertIn("GeneAlpha", image)
        self.assertIn("unavailable", image)

    def test_integration_workbook_keeps_full_and_ranked_lists_separate(self):
        from types import SimpleNamespace
        from openpyxl import load_workbook
        from workflow.scripts.stage15.report import supplement
        from workflow.models import VERSION
        batch = SimpleNamespace(coverage=[], master=[], master_fields=["Trait"],
                                cfg=dict(pipeline_version=VERSION, models=dict(conditional_lmm=False)))
        opts = SimpleNamespace(traits=["Grain"])
        r = {"Gene_ID":"A", "QTL_ID":"region", "Trait":"Grain", "Priority_Class":"Novel_Strong_TierB",
             "BH_Planned":"0.7", "Evidence_Dimensions_Met":"2"}
        rows = [dict(r, Gene_ID="B", Priority_Class="Catalog_Hit"), r]
        supplement(batch, opts, [{"Trait":"Grain"}], [], rows, [], (["Trait"],[]), (["Taxa"],[]), self.out, regions=[])
        book = load_workbook(self.out/"Integrated_Evidence.xlsx", read_only=True)
        self.addCleanup(book.close)
        self.assertEqual(len(book.sheetnames), 5)
        self.assertEqual(book["Candidates"].max_row, 3)
        self.assertEqual(book["Catalog_Unmatched_A_B"].max_row, 2)
        self.assertFalse((self.out/"Split_Signal_Conditional.tsv").exists())

    def test_supplement_exports_split_diagnostics_when_enabled(self):
        import pandas as pd
        from types import SimpleNamespace
        from workflow.models import VERSION
        from workflow.scripts.stage09.split_checks import write_split
        from workflow.scripts.stage15.report import supplement
        left = dict(Trait="Grain", CHR="1", QTL_ID="L", Start="1", End="20", Rep_SNP="x", Rep_BP="10",
                    Evidence_Tier="Tier 1", Parent_Start="1", Parent_End="50", Signal_Count="2",
                    Signal_Index="1", Signal_Status="SPLIT_LOW_LD")
        right = dict(left, QTL_ID="R", Start="21", End="50", Rep_SNP="y", Rep_BP="30",
                     Evidence_Tier="Tier 3", Signal_Index="2")
        path = self.root/"Grain/Stage09_FineMapping_Audit/conditional/split_signal_conditional.tsv"
        write_split(path, [left,right], {"L":[right], "R":[left]}, {"x":0.01, "y":0.3},
                    {"L":{"y":0.7}, "R":{"x":0.02}}, 3)
        opts = SimpleNamespace(traits=["Grain"])
        for v in (VERSION, "4.6.0-rc.2", "4.6.0"):
            batch = SimpleNamespace(coverage=[], master=[left,right], master_fields=list(left),
                                    cfg=dict(pipeline_version=v, models=dict(conditional_lmm=True), finemapping={}),
                                    base=lambda t:self.root/t, values={"Grain":pd.Series([1,2,3])})
            dest = self.out/v
            supplement(batch, opts, [{"Trait":"Grain"}], [], [], [], (["Trait"],[]), (["Taxa"],[]), dest, regions=[])
            result = dest/"Split_Signal_Conditional.tsv"
            self.assertEqual(result.exists(), v!="4.6.0")
            if v!="4.6.0":
                self.assertEqual(result.read_text().splitlines()[1:], ["Grain\t"+r for r in path.read_text().splitlines()[1:]])

    def test_gene_catalog_rejects_partial_coordinates(self):
        from workflow.scripts.stage15.annotations import catalog
        path = self.root/"known.tsv"
        path.write_text("MSUID\tKnown_Symbol\tKnown_Traits\tCHR\tStart\tStop\nG\tGene\tMass\t\t22\t41\n")
        with self.assertRaisesRegex(ValueError, "coordinates"):
            catalog(path)

    def test_long_trait_title_leaves_room_for_model_counts(self):
        from workflow.scripts.stage15.style import title, plt
        fig = plt.figure(figsize=(10, 4.65))
        self.addCleanup(plt.close, fig)
        label = "X"*100 + "    |    " + "Detailed description across nine regions "*4 + "GEMMA Exact LMM"
        title(fig, label, "The secondary line must remain visible")
        fig.canvas.draw()
        main, note = [t.get_window_extent() for t in fig.texts]
        self.assertGreater(main.y0, note.y1)
        self.assertLess(main.x1, fig.bbox.x1)
        self.assertIn("GEMMA", fig.texts[0].get_text())

    def test_yaml_malformed_selections_have_a_user_error(self):
        from workflow.scripts.stage15.options import choices
        for raw in (dict(model=[]),dict(tiers=None),dict(threads="nan"),
                    dict(y_break={}),dict(y_break=True),dict(label_min_mlogp=True),
                    dict(formats=[1]),dict(loci=[{"trait":[],"chr":2,"pos":10}])):
            with self.subTest(config=raw), self.assertRaises(ValueError):
                choices(raw, ["One"], ["gemma_lmm"])

    def test_plot_only_startup_does_not_import_panel_build_tools_or_blas(self):
        source = ("import sys; sys.modules['pysam']=None; import gwas; "
                  "from workflow.scripts.stage15.command import publish; assert 'numpy' not in sys.modules")
        subprocess.run([sys.executable, "-c", source], cwd=ROOT, check=True)

    def test_ols_units_preserve_significance_and_legacy_floor_is_auditable(self):
        import numpy as np
        from scipy.stats import linregress
        from workflow.scripts.stage15.combinations import fit_effect
        x = np.array([0, 2, 2, 0, 1, 0, 2.])
        y = np.array([2, 5, 4, 1, 3, 2, 4.])
        ref = linregress(x,y)
        for factor in (1., 1e-8, 1e8):
            r = fit_effect(y*factor, x, [])
            self.assertAlmostEqual(ref.pvalue, r["P"], places=13)
            self.assertAlmostEqual(ref.stderr, r["SE"]/factor)
            self.assertAlmostEqual(ref.slope, r["Beta"]/factor)
        self.assertGreater(fit_effect(y*1e-8, x, [])["Legacy_P"], .98)
        self.assertEqual(fit_effect(x*2, x, [])["Status"], "NO_RESIDUAL_VARIATION")

    def test_configured_anchors_are_separate_and_do_not_admit_unrelated_haplotypes(self):
        from workflow.scripts.stage15.evidence import candidate_haplotypes
        config = {"finemapping":{"conditional_anchors":[dict(name="Control", gene_id="G2")]}}
        hap = dict(QTL_ID="R", Gene_ID="G1")
        anchor = dict(QTL_ID="Anchor_Control", Gene_ID="G2")
        candidates = {("R","G1"):hap}
        self.assertEqual(candidate_haplotypes([hap,anchor], candidates, config), [hap])
        for bad in (dict(anchor,Gene_ID="G3"), dict(anchor,QTL_ID="Anchor_other")):
            with self.assertRaises(ValueError):
                candidate_haplotypes([hap,bad], candidates, config)

    def test_empty_sensitivity_still_requires_stage14_schema(self):
        from workflow.scripts.stage15.source import read_audit
        from workflow.scripts.stage14.audit_robustness import AUDIT_COLUMNS
        path = self.root/"audit.tsv"
        path.write_text("Trait\tQTL_ID\n")
        with self.assertRaises(ValueError):
            read_audit(path)
        path.write_text("\t".join(AUDIT_COLUMNS)+"\n")
        self.assertEqual(read_audit(path), (AUDIT_COLUMNS, []))

    def test_strata_retain_admixed_in_table_and_exclude_it_from_the_best_cluster(self):
        from workflow.scripts.stage15.locus import contrasts
        import pandas as pd
        data = pd.DataFrame(dict(Dosage_A1=[0,2]*10, Value=list(range(20)), Subspecies="Indica",
                                 Subpop=["Admixed"]*12+["Subpop6"]*8))
        rows, selected = contrasts(data)
        self.assertIn("Admixed", [r["Group"] for r in rows])
        self.assertEqual([r["Group"] for r,_ in selected], ["All","Indica","Subpop6"])

    def test_admixture_phenotype_test_uses_three_observations_per_group(self):
        from workflow.scripts.stage15.population import group_panels
        from workflow.scripts.stage15.style import plt
        from types import SimpleNamespace
        import pandas as pd
        atlas = SimpleNamespace(has_subspecies=False, samples=pd.DataFrame(dict(Subpop=["A"]*3+["B"]*2+["C"]*3)))
        batch = SimpleNamespace(values=pd.DataFrame({"Height":range(8)}),cfg=dict(random_seed=0),names=["Height"])
        fig,axes = plt.subplots(1,2)
        self.addCleanup(plt.close,fig)
        rows = group_panels(axes, batch, atlas, "Height")
        self.assertEqual([r["Group"] for r in rows if r["In_Test"]=="Yes"], ["A","C"])

    def test_v2_warning_threshold_and_exact_pin_selection(self):
        from workflow.scripts.stage15.options import choices
        from workflow.scripts.stage15.manhattan import chosen
        select = lambda **kw: choices(kw, ["Sugar"], ["gemma_lmm"])
        self.assertEqual(select(tier_label_mins="1,2,3").mins[-1],7.)
        self.assertEqual(select(label_min_mlogp=4.).mins[-1],6.5)
        rec = dict(QTL_ID="QTL_Chr1_2.58Mb", Plot_Tier_Key="Tier 1", Model_Peak_mlogP=7.,
                   Model_Peak_GX=1, Matched_Known_Gene="", All_Known_Genes_50kb="", Status="OK")
        self.assertFalse(chosen([rec],select(pin_labels="Chr1"),10))
        self.assertTrue(chosen([rec],select(pin_labels="QTL_CHR1_2.58MB"),10))

    def test_candidate_labels_keep_qtl_identity_and_allow_exact_pins(self):
        from workflow.scripts.stage15.peaks import add_candidates
        from workflow.scripts.stage15.manhattan import chosen
        from workflow.scripts.stage15.options import choices
        peaks = [dict(QTL_ID="q", Trait="A", Status="OK", Plot_Tier_Key="Tier 1", Model_Peak_GX=10,
                      Matched_Known_Gene="",All_Known_Genes_50kb="", Model_Peak_mlogP=7.)]
        a = dict(Trait="A", QTL_ID="q", Gene_ID="Gene1", Priority_Class="Novel_Star_TierA")
        add_candidates(peaks, [a, dict(a,Gene_ID="Gene2"), dict(a,Gene_ID="Gene3",Trait="B"),
                               dict(a,Gene_ID="Gene4", Priority_Class="Novel_Strong_TierB")])
        self.assertEqual(peaks[0]["TierA_Genes"],"Gene1; Gene2")
        opts = choices({}, ["A"],["gemma_lmm"])
        self.assertIn("Gene1", chosen(peaks,opts,10)[0][3])
        opts.pin_labels = ["Gene2"]
        self.assertIn("Gene2", chosen(peaks,opts,10)[0][3])
        opts.no_candidate_labels = True
        self.assertEqual(chosen(peaks,opts,10), [])

    def test_selected_traits_workbook_is_available_for_custom_plots(self):
        from workflow.scripts.stage15.report import selection_book
        from openpyxl import load_workbook
        from types import SimpleNamespace
        meta = [dict(Trait="A"),dict(Trait="B")]
        p = dict(Trait="A", QTL_ID="q", Status="OK", Model="emmax")
        plate = [SimpleNamespace(peaks=[p,dict(p,Model="gemma_lmm"),dict(p,Status="NO_MARKER", QTL_ID="v")])]
        selection_book(self.out,meta,plate)
        book = load_workbook(self.out/"00_Selected_Traits_QTL_Summary.xlsx",read_only=True)
        self.addCleanup(book.close)
        fields,*rows = list(book.worksheets[0].values)
        self.assertEqual([r[fields.index("N_Model_Peaks")] for r in rows],[2,0])
        self.assertEqual([r[fields.index("N_Regions_With_Peak")] for r in rows],[1,0])
        self.assertEqual(book["02_Plotted_Tier_QTL_Peaks"].max_row,3)

    def test_landscape_labels_shared_regions_and_custom_categories(self):
        from workflow.scripts.stage15.population import landscape, shared_regions
        from workflow.scripts.stage15.annotations import Atlas
        from workflow.scripts.stage15.options import choices
        meta = self.root/"meta.tsv"
        meta.write_text("Trait\tCategory\nA\tCategoryAlpha\nB\tCategoryBeta\n")
        opts = choices(dict(formats="svg",trait_meta=meta), ["A","B"], ["gemma_lmm"])
        atlas = Atlas(opts,["s"],{"s":"G1"})
        q = dict(Trait="A", QTL_ID="Q", CHR=3, Start=10, End=20, Rep_BP=15, Rep_SNP="X",
                 Min_P=1e-7, Evidence_Tier="Tier 1")
        qtls = [q,dict(q,Trait="B")]
        regions = shared_regions(qtls,atlas.family)
        regions[0]["Known_Genes_In_Hotspot"] = "Example"
        landscape(regions,qtls,atlas,self.out)
        plate = next(self.out.glob("*.svg")).read_text()
        for name in ("CategoryAlpha","CategoryBeta","H01","Example"):
            self.assertIn(name,plate)
