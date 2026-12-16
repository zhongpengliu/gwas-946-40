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
    def check_dag(self, workdir, use_bpea):
        import yaml

        config = yaml.safe_load((ROOT / "config/config.yaml").read_text(encoding="utf-8"))
        self.assertEqual(len(set(config["traits"]["gwas_traits"])), 40)
        config["project_dir"] = str(ROOT)
        config["use_bpea"] = use_bpea
        for key in ("output_dir", "log_dir", "benchmark_dir", "tmpdir"):
            config[key] = str(workdir / key)
        for key, path in config["input"].items():
            stub = workdir / Path(path).name
            stub.touch()
            config["input"][key] = str(stub)
        for index in (".tbi", ".csi"):
            Path(config["input"]["vcf"] + index).touch()
        (workdir / "config").mkdir()
        (workdir / "config/config.yaml").write_text(yaml.safe_dump(config), encoding="utf-8")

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

    def test_bpea_modes(self):
        for enabled in (False, True):
            with self.subTest(use_bpea=enabled), tempfile.TemporaryDirectory() as tmp:
                self.check_dag(Path(tmp), enabled)


if __name__ == "__main__":
    unittest.main()
