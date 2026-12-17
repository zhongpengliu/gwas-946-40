"""Build both 40-trait DAGs in isolation. No analyses run on the empty input files."""
from pathlib import Path
import re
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
        config["input"]["traits_table"] = "traits.tsv"
        config["consensus"]["study_wide_n_traits"] = n
        config["project_dir"] = str(ROOT)
        config["use_bpea"] = use_bpea
        for key in ("output_dir", "log_dir", "benchmark_dir", "tmpdir"):
            config[key] = str(workdir / key)
        for key, path in config["input"].items():
            stub = workdir / Path(path).name
            stub.touch()
            config["input"][key] = str(stub)
        Path(config["input"]["chrom_map"]).write_text("Chr1\t1\nChr2\t2\n")
        for index in (".tbi", ".csi"):
            Path(config["input"]["vcf"] + index).touch()
        (workdir / "config").mkdir()
        (workdir / "config/config.yaml").write_text(yaml.safe_dump(config), encoding="utf-8")

    def check_dag(self, workdir, use_bpea):
        self.setup_inputs(workdir, use_bpea)
        result = subprocess.run(
            [SNAKEMAKE, "--snakefile", str(ROOT / "Snakefile"), "all", "--cores", "2",
             "--dry-run", "--quiet", "rules", "--nocolor"],
            cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        counts = dict(re.findall(r"^(s\d+_\w+)[ \t]+(\d+)", result.stdout, re.MULTILINE))
        for rule in ("s08_build_qtl_consensus", "s09_conditional_lmm",
                     "s09_lead_depth_and_complete_case", "s09_local_ldblock", "s09_susie_inf_finemap",
                     "s11_gene_prioritization", "s11_haplotype_validation",
                     "s12_backfill_and_manifest", "s12_plot_figures", "s12_write_report"):
            self.assertEqual(counts.get(rule), "40", f"{rule}\n{result.stdout}")
        for rule in ("s12_all_traits_summary", "s14_audit_robustness"):
            self.assertEqual(counts.get(rule), "1", f"{rule}\n{result.stdout}")
        self.assertEqual(counts.get("s06_bpea"), "40" if use_bpea else None, result.stdout)

    def test_independent_steps_with_one_new_trait(self):
        self.check_steps(True)

    def test_optional_analyses_absent_including_from_report_dependencies(self):
        self.check_steps(False)

    def check_steps(self, diagnostics):
        import yaml
        # Use Snakemake's own list of products as empty inputs for the next dry run.
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp).resolve()
            self.setup_inputs(directory, False, 1)
            config = directory / "config/config.yaml"
            if not diagnostics:
                cfg = yaml.safe_load(config.read_text())
                cfg["models"].update(conditional_lmm=False, ldblockshow=False,
                                     emmax=False, emmax_cov=False, blink=False)
                cfg["finemapping"]["susie_source_model"] = "rmvp_mlm"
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
                if not diagnostics:
                    for word in ("/ldblock/", "/conditional/", "/emmax/", "/blink/"):
                        self.assertFalse(any(word in path for path in files), (stage, word))
                for file in files:
                    path = Path(file)
                    self.assertTrue(path.is_relative_to(out))
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.touch(exist_ok=False)

    def test_bpea_modes(self):
        for enabled in (False, True):
            with self.subTest(use_bpea=enabled), tempfile.TemporaryDirectory() as tmp:
                self.check_dag(Path(tmp), enabled)


if __name__ == "__main__":
    unittest.main()
