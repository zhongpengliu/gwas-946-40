#!/usr/bin/env python3
"""Create one independent rice GWAS run, or execute just one numbered step."""
import argparse
import csv
import hashlib
import re
import shutil
import subprocess
from pathlib import Path

import yaml

from workflow.models import validate_models
from workflow.scripts.stage02.align_curated_phenotypes import read_heritability, read_unique, trait_values
from workflow.scripts.stage03.panel import check_panel
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight

ROOT = Path(__file__).resolve().parent
STEPS = [f"{i:02}" for i in range(15)]
NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")


def select_traits(table, selected):
    """First column = sample ID. By default every other column is quantitative."""
    with table.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"), [])
    traits = selected if selected is not None else header[1:]
    if not header or not traits or len(set(traits)) != len(traits):
        raise ValueError("Expected a TSV with an ID column and distinct trait columns")
    for trait in traits:
        if not NAME.fullmatch(trait) or trait in (header[0], "Taxa"):
            raise ValueError(f"Invalid trait name: {trait!r}")
    rows = read_unique(table, "\t", None, traits)
    if any(any(c.isspace() for c in sid) for sid in rows):
        raise ValueError("Sample IDs cannot contain whitespace")
    for trait in traits:
        trait_values(rows, rows, trait)
    return traits, rows


def initialize(args, run):
    if run.exists() or run.is_symlink():
        raise FileExistsError(f"Run already exists: {run}. Choose another name.")
    traits, rows = select_traits(args.table, args.traits)
    total = len(traits) if args.study_size is None else args.study_size
    if total < len(traits):
        raise ValueError("Study size cannot be smaller than the number of selected traits")
    cfg = yaml.safe_load(args.site.read_text())
    if not isinstance(cfg.get("prefix"), str) or not NAME.fullmatch(cfg["prefix"]):
        raise ValueError("Use a filename prefix without directory components for the genotype panel")
    for section in ("runtime", "input"):
        for key, value in cfg[section].items():
            if isinstance(value, str) and value.startswith("~/"):
                cfg[section][key] = str(Path(value).expanduser())
    if "use_bpea" in cfg:
        raise ValueError("Remove the legacy use_bpea setting. Use models.bpea or --bpea/--no-bpea.")
    if args.bpea is not None:
        cfg["models"]["bpea"] = args.bpea
    validate_models(cfg)
    limit = cfg["slurm"].get("max_threads")
    if limit is not None and (type(limit) is not int or limit < 1):
        raise ValueError("slurm.max_threads must be a positive integer or null")
    cfg["traits"].update(primary_trait=traits[0], gwas_traits=traits)
    cfg["consensus"]["study_wide_n_traits"] = total
    cfg.update(project_dir=str(ROOT), output_dir=str(run / "output"), log_dir=str(run / "log"),
               tmpdir=str(run / "tmp"), benchmark_dir=str(run / "benchmarks"),
               env_versions_file=str(run / "Stage00/env_versions.json"))
    cfg["input"]["traits_table"] = str(run / "input/traits.tsv")
    cfg["input"].pop("heritability_table", None)
    if args.heritability:
        read_heritability(args.heritability, traits)
        cfg["input"]["heritability_table"] = str(run / "input/h2.csv")
    panel_source = args.panel or cfg.get("panel_dir")
    if panel_source:
        panel = Path(panel_source).expanduser().resolve()
        ids = check_panel(panel, cfg["prefix"], cfg["structure"]["pca_num_pcs"], cfg["models"]["ldblockshow"])
        absent = set(ids) - rows.keys()
        if absent:
            raise ValueError(f"{len(absent)} panel samples absent. Keep their rows with NA phenotypes.")
        for trait in traits:
            trait_values(rows, ids, trait)
        cfg["input"].pop("vcf", None)
        cfg["input"].pop("keep_samples_list", None)
        cfg["panel_dir"] = str(panel)
    else:
        cfg.pop("panel_dir", None)
    # Legacy tool commands use unquoted paths. Reject shell metacharacters early.
    for value in [ROOT, run, cfg.get("panel_dir", ""), *cfg["input"].values(), *cfg["runtime"].values()]:
        if str(value) and not re.fullmatch(r"[\w./+-]+", str(value)):
            raise ValueError(f"Unsupported tool or working path: {value}")
    run.mkdir(parents=True)
    for folder in ("input", "config", "log", "tmp"):
        (run / folder).mkdir()
    # Freeze only the selected columns. Later edits to the incoming file cannot mix batches.
    with (run / "input/traits.tsv").open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["Taxa", *traits])
        for sid, row in rows.items():
            writer.writerow([sid, *(row[t].strip() for t in traits)])
    if args.heritability:
        shutil.copyfile(args.heritability, run / "input/h2.csv")
    (run / "profiles").symlink_to(ROOT / "profiles", target_is_directory=True)
    (run / "config/config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True))
    print(f"{run} | samples={len(rows)} traits={len(traits)} study_size={total}")
    print("Selected:", ", ".join(traits))
    print("Enabled:", ", ".join(k for k, v in cfg["models"].items() if v))


def execute(args, run):
    config = run / "config/config.yaml"
    cfg = yaml.safe_load(config.read_text())
    if cfg["output_dir"] != str(run / "output") or cfg["project_dir"] != str(ROOT):
        raise ValueError("Run paths changed. Initialize a new run.")
    step = args.step
    if "panel_dir" in cfg and step in ("01", "03"):
        raise ValueError("Panel reuse is read-only. Skip stages 01 and 03.")
    # Stop before invoking Snakemake if any product of this step already exists.
    out = run / "output"
    patterns = [f"Stage{step}*", f"traits/*/Stage{step}*", f"traits/*/*/Stage{step}*"]
    if step == "12":
        patterns.extend(["AllTraits_Master_*", "AllTraits_Pipeline_*", "AllTraits_Tier_x_*"])
    if step == "14":
        patterns.append("AllTraits_Tier_Robustness.*")
    for pattern in patterns:
        existing = next(out.glob(pattern), None)
        if existing is not None:
            raise ValueError(f"Stage output exists: {existing}. Use a new run.")
    if any((run / ".snakemake/locks").glob("*.lock")):
        raise ValueError("Snakemake holds a lock. Wait for the controller to exit and review its log.")
    if step == "00":
        if args.dry_run:
            raise ValueError("00 is a real environment check. Omit --dry-run.")
        (run / "Stage00").mkdir()
        cmd = ["bash", str(ROOT / "env/check_env.sh"), str(config), "--out-json", cfg["env_versions_file"]]
    else:
        if not args.dry_run:
            if not Path(cfg["env_versions_file"]).is_file():
                raise ValueError("Run Stage 00 and check its log first")
            read_preflight(cfg["env_versions_file"], hashlib.sha256(config.read_bytes()).hexdigest(),
                           cfg["models"]["bpea"])
            if step in {"04", "05", "09", "11"}:
                check_panel(Path(cfg.get("panel_dir", out)), cfg["prefix"],
                            cfg["structure"]["pca_num_pcs"], cfg["models"]["ldblockshow"])
        cmd = [cfg["runtime"]["snakemake_bin"], "-s", str(ROOT / "workflow/step.smk"),
               "selected_step", "--scheduler", "greedy", "--config", "step=s" + step]
        if args.local is not None:
            cmd.extend(["--cores", str(args.local)])
        else:
            cmd.extend(["--profile", "profiles/cluster_generic"])
            if cfg["slurm"].get("max_threads"):
                cmd.extend(["--max-threads", str(cfg["slurm"]["max_threads"])])
        if args.dry_run:
            cmd.append("--dry-run")
    raise SystemExit(subprocess.run(cmd, cwd=run).returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    init = commands.add_parser("init", help="Create runs/NAME from a phenotype TSV")
    init.add_argument("name")
    init.add_argument("table", type=Path)
    init.add_argument("--traits", nargs="+", help="Use only these columns, in order")
    init.add_argument("--study-size", type=int, help="Total planned traits if running a subset")
    init.add_argument("--panel", type=Path, help="Previous output directory containing Stage01 and Stage03")
    init.add_argument("--site", type=Path, default=ROOT / "config/config.yaml")
    init.add_argument("--heritability", type=Path, help="Optional CSV with output_col,H2")
    init.add_argument("--bpea", action=argparse.BooleanOptionalAction, default=None)
    stage = commands.add_parser("step", allow_abbrev=False,
                                help="Run one stage without scheduling earlier or later stages")
    stage.add_argument("name")
    stage.add_argument("step", choices=STEPS)
    stage.add_argument("--dry-run", action="store_true")
    stage.add_argument("--local", type=int, metavar="CORES", help="Run on this node without Slurm")
    args = parser.parse_args()
    if args.command == "step" and args.local is not None and args.local < 1:
        parser.error("--local requires a positive number of CPU cores")
    if not NAME.fullmatch(args.name):
        parser.error("Unsafe run name")
    run = ROOT / "runs" / args.name
    try:
        if args.command == "init":
            initialize(args, run)
        else:
            execute(args, run)
    except (ValueError, OSError, csv.Error, yaml.YAMLError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
