"""Controller & manifest regression tests without Slurm or project data."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml

from workflow.scripts.downstream.integrate_known_genes_and_candidates import parse_haplotype_summary, verify_manifest
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight

ROOT = Path(__file__).resolve().parents[1]


class WorkflowControllerTest(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.d = Path(d.name)
        self.env = dict(os.environ, GWAS_BOOTSTRAP_PYTHON=sys.executable, SLURM_SUBMIT_DIR=d.name)
        self.cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        self.cfg.update(project_dir=d.name, output_dir=str(self.d / "output"))
        (self.d / "config").mkdir()
        (self.d / "env").mkdir()
        (self.d / "profiles").symlink_to(ROOT / "profiles", target_is_directory=True)
        self.config = self.d / "config/config.yaml"

    def shell(self, file, *args, check=True):
        return subprocess.run(["bash", str(ROOT / file), *args], cwd=self.d, env=self.env,
                              capture_output=True, text=True, check=check, timeout=30)

    def test_bpea_mode_and_overrides_reach_controller(self):
        # Stub both external commands. The wrapper and argv handling are real.
        (self.d / "env/check_env.sh").write_text('echo "$@" > checked\n')
        stub = self.d / "record"
        stub.write_text("#!/bin/bash\nprintf '%s\\n' \"$@\" > argv\n")
        stub.chmod(0o700)
        self.cfg["runtime"]["snakemake_bin"] = str(stub)
        self.config.write_text(yaml.safe_dump(self.cfg))
        launcher = "slurm/submit_pipeline_bpea.sbatch"
        snapshots = set()
        for options in [("--config downstream_tag=trial --dry-run",),
                        ("--config", "downstream_tag=trial", "-C", "use_bpea=true", "--dry-run")]:
            self.shell(launcher, "all", *options)
            args = (self.d / "argv").read_text().splitlines()
            self.assertEqual(args.count("--config"), 1)
            self.assertEqual(args[-2:], ["--", "all"])
            for arg in ("use_bpea=true", "downstream_tag=trial", "--dry-run"):
                self.assertIn(arg, args)
            snapshot, = [v.split("=", 1)[1] for v in args if v.startswith("env_versions_file=")]
            snapshots.add(snapshot)
            check = (self.d / "checked").read_text()
            self.assertIn("--use-bpea true", check)
            self.assertIn(snapshot, check.replace(str(self.d), str(self.d.resolve())))
        self.assertEqual(len(snapshots), 2)
        result = self.shell(launcher, "all", "--config use_bpea=false", check=False)
        self.assertNotEqual(result.returncode, 0)
        self.shell("slurm/submit_pipeline.sbatch", "all", "--config", "use_bpea=false")
        self.assertIn("use_bpea=false", (self.d / "argv").read_text().splitlines())

    def test_preflight_distinguishes_help_from_failure(self):
        # Stand in for the site-specific executables. The full gate still runs.
        stub = self.d / "singularity"
        stub.write_text(
            '#!/bin/bash\nif [[ "$5" == gemma ]]; then echo "$GEMMA_MSG" >&2; exit "$GEMMA_RC"; fi\n'
            'if [[ "$5" == emmax-kin-intel64 ]]; then yes "$(printf "1 %.0s" {1..32})" | head -32 > "${10}"; fi\n'
            'if [[ "$5" == emmax-intel64 ]]; then yes "snp 0 0 0.5" | head -100 > "${16}.ps"; fi\n'
            'echo "PKGS_OK= TRUE"\n'
        )
        stub.chmod(0o700)
        self.env["PATH"] = str(self.d) + os.pathsep + self.env["PATH"]
        conda = self.d / "conda.sh"
        conda.write_text("conda() { :; }\npython() { echo OK; }\nRscript() { echo OK; }\n")
        (self.d / "susieinf").mkdir()
        (self.d / "susieinf/susieinf.py").touch()
        self.cfg["input"] = {"traits_table": str(stub)}
        runtime = self.cfg["runtime"]
        for key in ("snakemake_bin", "sif", "host_python", "host_rscript", "blink_rscript", "hite_python", "host_plink"):
            runtime[key] = str(stub)
        for key in ("ricepilaf_dir", "susie_inf_dir", "r_libs_dir"):
            runtime[key] = str(self.d)
        runtime["conda_sh"] = str(conda)
        runtime.pop("bpea_bin", None)
        self.config.write_text(yaml.safe_dump(self.cfg))
        snapshot = self.d / "env.json"
        for rc, text, expected in [(1, "Usage: GEMMA -h", True),
                                   (127, "Usage: GEMMA -h", False),
                                   (1, "FATAL: gemma --version not found", False),
                                   (1, "ERROR: unavailable", False)]:
            self.env.update(GEMMA_RC=str(rc), GEMMA_MSG=text)
            run = self.shell("env/check_env.sh", "--use-bpea", "false", "--out-json", snapshot, check=False)
            self.assertEqual(run.returncode == 0, expected, run.stdout + run.stderr)
            status = json.loads(snapshot.read_text())
            self.assertEqual(status["status"], "PASS" if expected else "FAIL")
            self.assertFalse(status["use_bpea"])

    def test_preflight_snapshot_validation(self):
        f = self.d / "snapshot.json"
        digest = hashlib.sha256(b"cfg").hexdigest()
        valid = dict(config_sha256=digest, use_bpea=True, status="PASS")
        f.write_text(json.dumps(valid))
        self.assertEqual(read_preflight(f, digest, True), valid)
        self.assertEqual(read_preflight("", digest, True), "Not_Recorded_Before_Run")
        for diff in [dict(status="FAIL"), dict(use_bpea=False), dict(config_sha256="old")]:
            f.write_text(json.dumps(dict(valid, **diff)))
            with self.assertRaises(ValueError):
                read_preflight(f, digest, True)

    def test_missing_depth_is_not_a_haplotype(self):
        strat = self.d / "haps.tsv"
        strat.write_text("QTL_ID\tGene_ID\tSubpop_Stratum\tHap_Group\tN\tMean_Trait\n"
                         "q\tg\tAll\tHap_A\t10\t1\nq\tg\tAll\tDepth_Missing\t20\t100\n")
        self.assertEqual(parse_haplotype_summary(strat), {})
        with strat.open("a") as fh:
            fh.write("q\tg\tAll\tHap_B\t10\t3\n")
        self.assertIn("delta=2.00", parse_haplotype_summary(strat)["q", "g"])

    def test_cross_trait_manifest_consistency(self):
        record = dict(config_sha256="base", pipeline_version="3.5.0", use_bpea=True, trait="t1",
                      downstream_tag="run", effective_config_sha256="1" * 64, env_versions="Not_Recorded_Before_Run")
        key = verify_manifest(record, "base", "t1", "run")
        record["trait"] = "t2"
        self.assertEqual(verify_manifest(record, "base", "t2", "run", key), key)
        for diff in [dict(use_bpea=False), dict(use_bpea="true"), dict(trait="t1"),
                     dict(downstream_tag="stale"), dict(effective_config_sha256="2" * 64),
                     dict(pipeline_version="3.4.0"), dict(config_sha256="old"), dict(env_versions={})]:
            with self.assertRaises(ValueError):
                verify_manifest(dict(record, **diff), "base", "t2", "run", key)
        with self.assertRaises(ValueError):
            verify_manifest(dict(record, downstream_tag="trial_no_bpea"), "base", "t2", "trial_no_bpea")

    def test_status_retries_are_bounded(self):
        # Stub commands in a temporary search path, regardless of local Slurm installation.
        src = (ROOT / "profiles/cluster_generic/status.sh").read_text()
        status = self.d / "status.sh"
        status.write_text(src.replace("/opt/gridview/slurm/bin", str(self.d)))
        for name, body in [("timeout", 'shift; exec "$@"'), ("squeue", "exit 1"), ("sacct", 'echo "$MOCK_STATE"'), ("sleep", "exit 0")]:
            exe = self.d / name
            exe.write_text("#!/bin/bash\n" + body + "\n")
            exe.chmod(0o700)
        for state, expected in [("COMPLETED", "success"), ("CANCELLED by 5", "failed"),
                                ("PENDING", "running"), ("", "")]:
            self.env["MOCK_STATE"] = state
            run = self.shell(status, "42;cluster", check=False)
            self.assertEqual(run.stdout.strip(), expected)
            self.assertEqual(run.returncode == 0, bool(state))

    @unittest.skipUnless(shutil.which("snakemake") and
                         importlib.util.find_spec("snakemake_executor_plugin_cluster_generic"),
                         "Snakemake cluster-generic plugin unavailable")
    def test_profile_detects_param_changes(self):
        # Exercise real metadata and launcher-like options using a tiny local rule.
        (self.d / "Snakefile").write_text(
            'rule example:\n    output: "done"\n    params: x=config["threshold"]\n    shell: "echo {params.x} > {output}"\n')
        cmd = ["snakemake", "--profile", "profiles/cluster_generic", "--executor", "local",
               "--cores", "1", "--config"]
        subprocess.run(cmd + ["threshold=1", "--", "example"], cwd=self.d, capture_output=True, check=True, timeout=30)
        changed = subprocess.run(cmd + ["threshold=2", "-n", "--", "example"], cwd=self.d, capture_output=True,
                                 text=True, timeout=30, check=True)
        self.assertIn("Params have changed", changed.stdout + changed.stderr)


if __name__ == "__main__":
    unittest.main()
