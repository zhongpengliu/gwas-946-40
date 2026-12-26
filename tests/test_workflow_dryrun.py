"""Plan each step in isolation. Stub only the files reported by earlier dry runs."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SNAKEMAKE = shutil.which("snakemake")


@unittest.skipUnless(SNAKEMAKE, "Snakemake is not installed")
class TestWorkflowDryRun(unittest.TestCase):
    def setup_inputs(self, workdir, use_bpea, n=40):
        import yaml

        config = yaml.safe_load((ROOT / "config/config.yaml").read_text(encoding="utf-8"))
        config["traits"].update(gwas_traits=[f"Trait_{i}" for i in range(n)], primary_trait="Trait_0")
        if n > 4:
            config["traits"]["gwas_traits"][1] = "annotate_shared"
        if n >= 4:
            config["traits"]["gwas_traits"][-3:] = ["X", "cov_X", "prep"]
        config["input"]["traits_table"] = "traits.tsv"
        config["consensus"]["study_wide_n_traits"] = n
        config["project_dir"] = str(ROOT)
        config["models"]["bpea"] = use_bpea
        config.pop("panel_dir")
        config["input"].update(vcf="data.vcf.gz", keep_samples_list="samples.txt")
        for key in ("output_dir", "log_dir", "benchmark_dir", "tmpdir"):
            config[key] = str(workdir / key)
        for key, path in config["input"].items():
            stub = workdir / Path(path).name
            stub.touch()
            config["input"][key] = str(stub)
        names = {i: f"Panel_Chr{i:02d}" for i in range(1,13)}
        config["panel_contigs"] = {"clean": names, "keep": names.copy()}
        Path(config["input"]["chrom_map"]).write_text("".join(f"{c}\t{i}\n" for i,c in names.items()))
        for index in (".tbi", ".csi"):
            Path(config["input"]["vcf"] + index).touch()
        (workdir / "config").mkdir()
        (workdir / "config/config.yaml").write_text(yaml.safe_dump(config), encoding="utf-8")

    def test_ld_uses_all_rice_chromosomes_within_cpu_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            self.setup_inputs(root, False, 1)
            out = root / "output_dir"
            panel = out / "Stage01_GenotypeQC"
            panel.mkdir(parents=True)
            for suffix in ("vcf.gz", "vcf.gz.tbi"):
                (panel / f"rice946.final_clean.{suffix}").touch()
            target = out / "Stage03_StructureLD/ld_decay/ld_decay.summary.tsv"
            for cores, workers in [(16, 12), (4, 4)]:
                plan = subprocess.run(
                    [SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), str(target),
                     "--dry-run", "--printshellcmds", "--cores", str(cores), "--config", "step=s03"],
                    cwd=root, text=True, capture_output=True, timeout=60)
                self.assertEqual(plan.returncode, 0, plan.stdout + plan.stderr)
                self.assertIn(f"--threads {workers} --sif", plan.stdout + plan.stderr)
                native = " ".join(f"Panel_Chr{i:02d}" for i in range(1, 13))
                self.assertIn("--chroms " + native, plan.stdout + plan.stderr)

    def test_independent_steps_with_one_new_trait(self):
        self.check_steps(True)

    def test_optional_analyses_absent_including_from_report_dependencies(self):
        self.check_steps(False)

    def test_explicit_fast3_scan_still_has_diagnostics(self):
        self.check_steps(True, fast3=True)

    def check_steps(self, diagnostics, n=1, bpea=False, fast3=False):
        import yaml
        # Use Snakemake's own list of products as empty inputs for the next dry run.
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp).resolve()
            self.setup_inputs(directory, bpea, n)
            config = directory / "config/config.yaml"
            if fast3:
                cfg = yaml.safe_load(config.read_text())
                cfg["models"]["fast3_qtn"] = True
                config.write_text(yaml.safe_dump(cfg))
            if not diagnostics:
                cfg = yaml.safe_load(config.read_text())
                cfg["models"].update(conditional_lmm=False, ldblockshow=False,
                                     emmax=False, emmax_cov=False, blink=False, mlmm=False,
                                     fast3_qtn=False, blupmrllm=False)
                del cfg["fast3"], cfg["blupmrllm"], cfg["bpea"]
                cfg["finemapping"]["susie_source_model"] = "rmvp_mlm"
                cfg["finemapping"]["input_mode"] = "wald"
                for key in ("blink_rscript", "r_libs_dir", "bpea_bin", "fast3_conda_env"):
                    cfg["runtime"].pop(key)
                config.write_text(yaml.safe_dump(cfg))
            out = directory / "output_dir"
            for index in range(1, 15):
                stage = f"s{index:02}"
                result = subprocess.run(
                    [SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                     "--cores", "2", "--summary", "--config", "step=" + stage],
                    cwd=directory, text=True, capture_output=True, timeout=60)
                self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
                files = [line.split("\t")[0] for line in result.stdout.splitlines()
                         if line.startswith(str(out) + "/")]
                self.assertTrue(files, (stage, result.stdout))
                if index == 1:
                    for name in ("s01_clean_vcf", "s01_ld_core", "s01_sparse", "s01_meff"):
                        self.assertIn(name, result.stdout)
                if index == 3:
                    self.assertIn("s03_kinship", result.stdout)
                    self.assertIn("s03_pca", result.stdout)
                if index == 1 and diagnostics:
                    self.assertTrue(any(path.endswith(".ldprune_hd.bed") for path in files))
                if index == 5 and diagnostics:
                    self.assertEqual(sum(path.endswith("/mlmm/mlmm_audit.json") for path in files), n)
                    self.assertEqual(any("/fast3_qtn/" in path for path in files), fast3)
                if index == 2:
                    self.assertEqual(sum("/traits_by_name/gemma." in f for f in files), n)
                if index == 4 and (n == 1 or not bpea):
                    plan = subprocess.run([SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                                           "--dry-run", "--printshellcmds", "--cores", "2", "--config", "step=s04"],
                                          cwd=directory, text=True, capture_output=True, timeout=60)
                    self.assertEqual(plan.returncode, 0, plan.stderr)
                    self.assertIn(f"-p {out}/Stage02_Phenotype/traits_by_name/gemma.Trait_0.txt", plan.stdout + plan.stderr)
                    self.assertIn("s04_chromosome_panel", plan.stdout)
                    self.assertIn("s04_rmvp_mlm_trait", plan.stdout)
                    self.assertIn("--rename-chrs", plan.stdout)
                    self.assertIn("Panel_Chr01", plan.stdout)
                    if diagnostics:
                        self.assertIn("s04_emmax_cov.Trait_0.log", plan.stdout)
                        self.assertIn("s04_emmax.Trait_0.log", plan.stdout)
                    for model in ("gemma_lmm", "rmvp_mlm"):
                        self.assertIn(f"s04_plot_{model}.Trait_0.log", plan.stdout)
                    if n >= 4:
                        for stem in ("emmax_cov.X", "emmax.cov_X", "emmax.prep"):
                            for suffix in ("log", "tsv"):
                                self.assertIn(f"s04_{stem}.{suffix}", plan.stdout + plan.stderr)
                                self.assertIn(f"s04_plot_{stem}.{suffix}", plan.stdout + plan.stderr)
                if index == 7 and n > 4:
                    plan = subprocess.run([SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                                           "--dry-run", "--cores", "2", "--config", "step=s07"],
                                          cwd=directory, text=True, capture_output=True, timeout=60)
                    self.assertEqual(plan.returncode, 0, plan.stderr)
                    for suffix in ("log", "tsv"):
                        self.assertIn(f"stage07/s07_magma_annotate_shared.{suffix}", plan.stdout + plan.stderr)
                        self.assertIn(f"stage07/shared/magma_annotation.{suffix}", plan.stdout + plan.stderr)
                if index == 9 and n == 1:
                    plan = subprocess.run([SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                                           "--dry-run", "--printshellcmds", "--cores", "2", "--config", "step=s09"],
                                          cwd=directory, text=True, capture_output=True, timeout=60)
                    self.assertEqual(plan.returncode, 0, plan.stdout + plan.stderr)
                    mode = "matched" if diagnostics else "wald"
                    self.assertIn("--input-mode " + mode, plan.stdout)
                    self.assertEqual("--gemma-log " in plan.stdout, diagnostics)
                    if diagnostics:
                        self.assertIn("gemma_lmm.Trait_0.log.txt", plan.stdout)
                if index == 6:
                    self.assertEqual(sum(p.endswith("/bpea/qtl.intervals.tsv") for p in files), n if bpea else 0)
                if index in (7, 8, 9, 10, 11, 12):
                    suffix = {7: ".genes.fdr.tsv", 8: "/Master_QTL_Consensus.tsv",
                              9: "/susie_summary.json", 10: "/ricepilaf",
                              11: "/Top_Gene_Haplotype_Contrasts.tsv", 12: "/Final_Integrated_GWAS_Report.md"}
                    self.assertEqual(sum(p.endswith(suffix[index]) for p in files), n)
                if index == 5:
                    self.assertEqual(sum(p.endswith("/null_fit_scale_probe.tsv") for p in files), n if fast3 else 0)
                if index == 8:
                    for filename in ("InterChr_LD_Supplement.tsv","InterChr_LD_Subgroups.tsv"):
                        self.assertEqual(sum(p.endswith("/"+filename) for p in files),n)
                if index == 11:
                    for filename in ("Haplotype_Missingness_Audit.tsv","Haplotype_Depth_Diagnostics.tsv"):
                        self.assertEqual(sum(p.endswith("/"+filename) for p in files), n)
                    self.assertEqual(sum(p.endswith("/Panel_Call_Rates.imiss") for p in files),1)
                if index == 14:
                    self.assertEqual(sum("AllTraits_Model_Sensitivity." in p for p in files),1)
                    self.assertEqual(sum("AllTraits_Tier_Robustness." in p for p in files), 1)
                if not diagnostics and index in (7, 9):
                    plan = subprocess.run([SNAKEMAKE, "-s", str(ROOT / "workflow/step.smk"), "selected_step",
                                           "--dry-run", "--cores", "2", "--config", "step=" + stage],
                                          cwd=directory, text=True, capture_output=True, timeout=60)
                    self.assertEqual(plan.returncode, 0, plan.stderr)
                    expected = "gemma_lmm" if index == 7 else "rmvp_mlm"
                    self.assertIn(f"/std/{expected}.Trait_0.gwas.tsv", plan.stdout + plan.stderr)
                    if index == 7:
                        self.assertNotIn("/std/rmvp_mlm.Trait_0.gwas.tsv", plan.stdout + plan.stderr)
                if not diagnostics:
                    for word in ("/ldblock/", "/conditional/", "/emmax/", "/blink/", "/mlmm/", ".ldprune_hd."):
                        self.assertFalse(any(word in path for path in files), (stage, word))
                for file in files:
                    path = Path(file)
                    self.assertTrue(path.is_relative_to(out))
                    path.parent.mkdir(parents=True, exist_ok=True)
                    if path.name == "ricepilaf":
                        path.mkdir()
                        for product in ("ricepilaf_top_genes.tsv", "ricepilaf_boundary_ties.tsv",
                                        "ricepilaf_window_qc.tsv", "ricepilaf.done"):
                            (path/product).touch()
                    elif path.name == "db" and index == 10:
                        path.mkdir()
                    else:
                        path.touch(exist_ok=False)

    def test_bpea_modes(self):
        for enabled in (False, True):
            with self.subTest(use_bpea=enabled):
                self.check_steps(True, n=40, bpea=enabled)


if __name__ == "__main__":
    unittest.main()
