"""Controller & manifest regression tests without Slurm or project data."""
import hashlib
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
        self.env = dict(os.environ, SLURM_SUBMIT_DIR=d.name)
        self.cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
        self.cfg.update(project_dir=d.name, output_dir=str(self.d / "output"))
        (self.d / "config").mkdir()
        (self.d / "env").mkdir()
        (self.d / "profiles").symlink_to(ROOT / "profiles", target_is_directory=True)
        self.config = self.d / "config/config.yaml"

    def shell(self, file, *args, check=True):
        return subprocess.run(["bash", str(ROOT / file), *args], cwd=self.d, env=self.env,
                              capture_output=True, text=True, check=check, timeout=30)

    def test_stage_controller_cannot_lose_dry_run(self):
        self.env["HOME"] = str(self.d)
        bindir = self.d / "miniconda3/bin"
        bindir.mkdir(parents=True)
        stub = bindir / "python3"
        stub.write_text('#!/bin/bash\nprintf "%s\\n" "$@"\n')
        stub.chmod(0o700)
        self.env["PATH"] = str(bindir) + os.pathsep + self.env["PATH"]
        run = self.shell("slurm/stage.sbatch", "demo", "04", "--dry-run")
        self.assertEqual(run.stdout.splitlines(), ["gwas.py", "step", "demo", "04", "--dry-run"])
        run = subprocess.run([sys.executable, ROOT / "gwas.py", "step", "not_a_run", "04", "--local", "0"],
                             capture_output=True, text=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("positive", run.stderr)

    def test_cluster_submission_uses_site_values_and_no_memory_flags(self):
        profile = yaml.safe_load((self.d / "profiles/cluster_generic/config.yaml").read_text())
        self.cfg["slurm"] = dict(account="my_account", qos="standard", partition="short", exclude="test3")
        self.config.write_text(yaml.safe_dump(self.cfg))
        fake = self.d / "sbatch"
        fake.write_text('#!/bin/bash\nprintf "%s\\n" "$@"\n')
        fake.chmod(0o700)
        self.env["PATH"] = str(self.d) + os.pathsep + self.env["PATH"]
        command = profile["cluster-generic-submit-cmd"]
        self.assertNotIn("mem_mb", command)
        import shlex
        for key, value in (("threads", "8"), ("resources.runtime", "60"), ("rule", "s05_blink")):
            command = command.replace("{" + key + "}", value)
        result = subprocess.run(shlex.split(command) + ["job.sh"], cwd=self.d, env=self.env,
                                check=True, text=True, capture_output=True)
        for option in ("--account=my_account", "--qos=standard", "--partition=short", "--exclude=test3",
                       "--cpus-per-task=8", "--time=60"):
            self.assertIn(option, result.stdout.splitlines())
        self.assertNotIn("--mem", result.stdout)
        for path in (ROOT / "slurm").glob("*.sbatch"):
            self.assertNotIn("--mem", path.read_text(), path.name)

    def preflight(self, snapshot, check=True):
        # Mock only the expected reference lengths in this external-tool test process.
        command = ("import runpy, sys; sys.path.insert(0, sys.argv.pop(1)); "
                   "from workflow import genome_meta; genome_meta.NIPPONBARE_LENGTHS = dict.fromkeys(range(1,13),4); "
                   "runpy.run_path(sys.argv.pop(1), run_name='__main__')")
        return subprocess.run([sys.executable, "-c", command, str(ROOT), str(ROOT / "env/check_env.py"),
                               "--workers", "2", "--out-json", snapshot],
                              cwd=self.d, env=self.env, text=True, capture_output=True, check=check, timeout=30)

    def test_preflight_distinguishes_help_from_failure(self):
        # Stand in for the site-specific executables. The full gate still runs.
        stub = self.d / "singularity"
        stub.write_text(
            '#!/bin/bash\nif [[ "$1" == --directory ]]; then\n'
            '  [[ "$SCHED_OK" == yes ]] && echo ready > "$2/ready"\n  exit 0\nfi\n'
            'if [[ "$5" == gemma ]]; then echo "$GEMMA_MSG" >&2; exit "$GEMMA_RC"; fi\n'
            'if [[ "$5" == emmax-kin-intel64 ]]; then yes "$(printf "1 %.0s" {1..32})" | head -32 > "${10}"; fi\n'
            'if [[ "$5" == emmax-intel64 ]]; then yes "snp 0 0 0.5" | head -100 > "${16}.ps"; fi\n'
            'echo "PKGS_OK= TRUE"\n'
        )
        stub.chmod(0o700)
        self.env["PATH"] = str(self.d) + os.pathsep + self.env["PATH"]
        conda = self.d / "conda.sh"
        conda.write_text("conda() { :; }\nRscript() { echo OK; }\nbash() { echo OK; }\n"
                         'python() { if [[ "$1" == *ricepilaf* ]]; then for output in "$@"; do :; done; '
                         'mkdir -p "$output"; printf "header\\nrow\\n" > "$output/ricepilaf_top_genes.tsv"; fi; echo OK; }\n')
        (self.d / "GAPIT").mkdir()
        (self.d / "GAPIT/DESCRIPTION").write_text("test")
        for path in ("callbacks/lift_over/util.py", "callbacks/summary/util.py", "callbacks/constants.py",
                     "config/parse_config.py", "static/app_data/annotations/Nb", "static/app_data/network_modules"):
            path = self.d / path
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
        (self.d / "susieinf").mkdir()
        (self.d / "susieinf/susieinf.py").touch()
        fasta, cmap = self.d/"genome.fa", self.d/"chrom.map"
        fasta.write_text("".join(f">Chr{c}\nACGT\n" for c in range(1,13)))
        cmap.write_text("".join(f"Chr{c}\t{c}\n" for c in range(1,13)))
        gff = self.d / "genes.gff3"
        gff.write_text("".join(f"Chr{c}\t.\tgene\t1\t4\t.\t+\t.\tID=G{c}\n" for c in range(1,13)))
        self.cfg["input"] = dict(traits_table=str(stub), chrom_map=str(cmap), ref_fasta=str(fasta), ref_gff3=str(gff))
        runtime = self.cfg["runtime"]
        for key in ("snakemake_bin", "sif", "host_python", "plot_python", "blink_rscript", "host_plink"):
            runtime[key] = str(stub)
        for key in ("ricepilaf_dir", "susie_inf_dir", "r_libs_dir"):
            runtime[key] = str(self.d)
        runtime["conda_sh"] = str(conda)
        runtime.pop("bpea_bin", None)
        self.config.write_text(yaml.safe_dump(self.cfg))
        snapshot = self.d / "env.json"
        self.env.update(GEMMA_RC="1", GEMMA_MSG="Usage: GEMMA -h", SCHED_OK="no")
        failure = self.preflight(snapshot, check=False)
        self.assertNotEqual(failure.returncode, 0)
        self.assertRegex(failure.stdout, r"\[FAIL\]\s+host\.snakemake_job")
        self.env["SCHED_OK"] = "yes"
        for rc, text, expected in [(1, "Usage: GEMMA -h", True),
                                   (127, "Usage: GEMMA -h", False),
                                   (1, "FATAL: gemma --version not found", False),
                                   (1, "ERROR: unavailable", False)]:
            self.env.update(GEMMA_RC=str(rc), GEMMA_MSG=text)
            run = self.preflight(snapshot, check=False)
            self.assertEqual(run.returncode == 0, expected, run.stdout + run.stderr)
            status = json.loads(snapshot.read_text())
            self.assertEqual(status["status"], "PASS" if expected else "FAIL")
            self.assertFalse(status["use_bpea"])
            self.assertIn("BLUPmrMLM", status["conda_envs"])
        self.cfg["models"].update(fast3_qtn=False, blink=False, mlmm=False, remmax=False)
        for key in ("blink_rscript", "r_libs_dir", "remmax_conda_env"):
            runtime.pop(key)
        self.config.write_text(yaml.safe_dump(self.cfg))
        self.env.update(GEMMA_RC="1", GEMMA_MSG="Usage: GEMMA -h")
        self.preflight(snapshot)
        envs = json.loads(snapshot.read_text())["conda_envs"]
        self.assertIn("BLUPmrMLM", envs)
        self.assertTrue({"Fast3VmrMLM", "GAPIT", "remmax_gmat"}.isdisjoint(envs))

        self.cfg["models"]["blupmrllm"] = False
        runtime.pop("fast3_conda_env")
        self.config.write_text(yaml.safe_dump(self.cfg))
        result = self.preflight(snapshot, check=False)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (self.d / "callbacks/summary/util.py").unlink()
        result = self.preflight(snapshot, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertRegex(result.stdout, r"\[FAIL\]\s+runtime\.ricepilaf_data")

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
        record = dict(config_sha256="base", pipeline_version="4.9.1", use_bpea=True, trait="t1",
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
        status = ROOT / "profiles/cluster_generic/status.sh"
        self.env["PATH"] = str(self.d) + os.pathsep + self.env["PATH"]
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

    @unittest.skipUnless(shutil.which("snakemake"), "Snakemake unavailable")
    def test_profile_detects_param_changes(self):
        # The executable may run in a different Python environment than this test process.
        help_text = subprocess.check_output(["snakemake","--help"],text=True,timeout=30)
        if "cluster-generic" not in help_text:
            self.skipTest("Snakemake launcher lacks the cluster-generic plugin")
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
