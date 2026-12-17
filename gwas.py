#!/usr/bin/env python3
"""Create one independent rice GWAS run, or execute just one numbered step."""
import argparse
import csv
import re
import shutil
import subprocess
from pathlib import Path

import yaml

from workflow.scripts.stage02.align_curated_phenotypes import number, read_unique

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
        values = {number(row[trait], f"{sid} {trait}") for sid, row in rows.items()}
        if len(values - {None}) < 2:
            raise ValueError(f"Missing or constant trait: {trait}")
    return traits, rows


def check_panel(panel, prefix, samples):
    """Reuse only an explicitly selected, matching Stage 01/03 panel."""
    geno = panel / "Stage01_GenotypeQC"
    structure = panel / "Stage03_StructureLD"
    required = [geno / "qc_metrics.json", geno / "03.variant_qc/variant_qc_stats.tsv"]
    required.extend(geno / f"{prefix}.{suffix}" for suffix in (
        "final_clean.bed", "final_clean.bim", "final_clean.fam", "final_clean.vcf.gz",
        "final_clean.vcf.gz.tbi", "keep.vcf.gz", "keep.vcf.gz.tbi",
        "ldprune_30k.bed", "ldprune_30k.bim", "ldprune_30k.fam"))
    required.extend(structure / name for name in (
        "covariates/pca_covariates.tsv", "covariates/q_emmax.txt", "covariates/q_gapit.tsv",
        "covariates/q_gemma.txt", "covariates/q_rmvp.tsv", "admixture/sample_subpop.tsv",
        "kinship/kinship.sXX.txt", "ld_decay/ld_decay.summary.tsv", "ldblock/global_ldblock.done"))
    missing = [str(path) for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise ValueError("Missing or empty panel input(s): " + ", ".join(missing))
    ids = [row.split()[1] for row in (geno / f"{prefix}.final_clean.fam").read_text().splitlines()]
    pcs = read_unique(structure / "covariates/pca_covariates.tsv", "\t", "IID", ("PC1",))
    subpop = read_unique(structure / "admixture/sample_subpop.tsv", "\t", "Sample", ("Subpop",))
    if not ids or len(set(ids)) != len(ids) or not set(ids) == set(pcs) == set(subpop):
        raise ValueError("FAM, PC and subpopulation sample IDs must match and be unique")
    absent = set(ids) - samples.keys()
    if absent:
        raise ValueError(f"{len(absent)} panel samples absent. Keep their rows with NA phenotypes.")
    with (structure / "kinship/kinship.sXX.txt").open() as stream:
        sizes = [len(line.split()) for line in stream]
    if sizes != [len(ids)] * len(ids):
        raise ValueError("Kinship dimensions do not match FAM")


def initialize(args, run):
    traits, rows = select_traits(args.table, args.traits)
    total = len(traits) if args.study_size is None else args.study_size
    if total < len(traits):
        raise ValueError("Study size cannot be smaller than the number of selected traits")
    cfg = yaml.safe_load(args.site.read_text())
    for section in ("runtime", "input"):
        for key, value in cfg[section].items():
            if isinstance(value, str) and value.startswith("~/"):
                cfg[section][key] = str(Path(value).expanduser())
    if cfg["models"].get("fast3_qei"):
        raise ValueError("This entry accepts independent quantitative traits only. Disable fast3_qei.")
    cfg["traits"].update(primary_trait=traits[0], gwas_traits=traits)
    cfg["consensus"]["study_wide_n_traits"] = total
    cfg["models"]["bpea"] = args.bpea
    cfg.update(project_dir=str(ROOT), output_dir=str(run / "output"), log_dir=str(run / "log"),
               tmpdir=str(run / "tmp"), benchmark_dir=str(run / "benchmarks"),
               env_versions_file=str(run / "Stage00/env_versions.json"))
    cfg["input"]["traits_table"] = str(run / "input/traits.tsv")
    cfg["input"].pop("heritability_table", None)
    if args.heritability:
        read_unique(args.heritability, ",", "output_col", ("H2",))
        cfg["input"]["heritability_table"] = str(run / "input/h2.csv")
    panel_source = args.panel or cfg.get("panel_dir")
    if panel_source:
        panel = Path(panel_source).expanduser().resolve()
        check_panel(panel, cfg["prefix"], rows)
        cfg["panel_dir"] = str(panel)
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
        cmd = [cfg["runtime"]["snakemake_bin"], "-s", str(ROOT / "workflow/step.smk"),
               "selected_step", "--config", "step=s" + step]
        if args.local:
            cmd.extend(["--cores", str(args.local)])
        else:
            cmd.extend(["--profile", "profiles/cluster_generic"])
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
    init.add_argument("--bpea", action="store_true")
    stage = commands.add_parser("step", help="Run one stage without scheduling earlier or later stages")
    stage.add_argument("name")
    stage.add_argument("step", choices=STEPS)
    stage.add_argument("--dry-run", action="store_true")
    stage.add_argument("--local", type=int, metavar="CORES", help="Run on this node without Slurm")
    args = parser.parse_args()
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
