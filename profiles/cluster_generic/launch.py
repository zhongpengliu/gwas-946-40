"""Controller shared by the two sbatch entry points."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys
import uuid

import yaml


def arguments(argv, require_bpea, default_mode):
    """Merge --config groups before Snakemake 8 can discard earlier groups."""
    target = argv[0] if argv else "all"
    extra = argv[1:]
    # Preserve the original sbatch interface with one quoted options string.
    if len(extra) == 1:
        extra = shlex.split(extra[0])
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("-C", "--config", nargs="*", action="append", default=[])
    parsed, options = parser.parse_known_args(extra)
    if any(x.split("=", 1)[0] in {"--configfile", "--configfiles"} for x in options):
        parser.error("Use config/config.yaml for both preflight and execution")
    overrides = {}
    for group in parsed.config:
        for item in group:
            key, sep, value = item.partition("=")
            if not sep or not key or key == "env_versions_file":
                parser.error(f"Invalid or reserved configuration key: {key}")
            if key in overrides and overrides[key] != value:
                parser.error(f"Conflicting --config values for {key}")
            overrides[key] = value
    mode = str(overrides.get("use_bpea", require_bpea or default_mode)).lower()
    if mode not in {"true", "1", "yes", "false", "0", "no"}:
        parser.error("use_bpea must be a boolean")
    enabled = mode in {"true", "1", "yes"}
    if require_bpea and not enabled:
        parser.error("submit_pipeline_bpea.sbatch requires use_bpea=true")
    overrides["use_bpea"] = str(enabled).lower()
    return target, options, overrides


def main():
    config_file = Path("config/config.yaml")
    cfg = yaml.safe_load(config_file.read_text(encoding="utf-8"))
    if Path(cfg["project_dir"]).resolve() != Path.cwd():
        sys.exit("Submit from the project root matching project_dir in config/config.yaml")
    target, options, overrides = arguments(
        sys.argv[2:], sys.argv[1] == "bpea", cfg.get("use_bpea", cfg["models"].get("bpea", False))
    )
    # Preflight happens before Snakemake takes its lock. Give every invocation
    # its own immutable path so concurrent controllers cannot overwrite one another.
    job = os.environ.get("SLURM_JOB_ID", "local")
    path = Path(cfg["output_dir"]) / "Stage00_Env" / f"env_versions.{job}.{uuid.uuid4().hex}.json"
    subprocess.run(["bash", "env/check_env.sh", str(config_file), "--out-json", str(path),
                    "--use-bpea", overrides["use_bpea"]], check=True)
    overrides["env_versions_file"] = str(path.resolve())
    cmd = [cfg["runtime"]["snakemake_bin"], "--profile", "profiles/cluster_generic",
           "--configfile", str(config_file), "--rerun-incomplete", *options,
           "--config", *(f"{k}={v}" for k, v in overrides.items()), "--", target]
    print(f"[Snakemake] target={target} use_bpea={overrides['use_bpea']} env={path}", flush=True)
    os.execvp(cmd[0], cmd)


if __name__ == "__main__":
    main()
