#!/usr/bin/env python3
"""Create one independent quantitative GWAS run, or execute just one numbered step."""
import sys
if sys.version_info < (3, 10):
    raise SystemExit(
        "This GWAS workflow requires Python >= 3.10 (got %d.%d.%d). "
        "Invoke with your configured host_python or set GWAS_PYTHON." % sys.version_info[:3]
    )

import argparse
import csv
import fcntl
import hashlib
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import yaml

from workflow.models import VERSION, analysis_tag
from workflow.site import load_site
from workflow.scripts.stage13.combine import combine
from workflow.scripts.stage02.align_curated_phenotypes import (
    excluded_observed, number, read_heritability, read_unique, trait_values, validate_traits,
)
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight

ROOT = Path(__file__).resolve().parent
STEPS = [f"{i:02}" for i in range(16)]
NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,99}")


def read_plan(path, selected):
    """Freeze one ordered Stage 13 family even when this batch covers only part."""
    if path is None:
        return None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, []) != ["Study", "Trait"]:
            raise ValueError("Expected Study and Trait columns in the plan TSV")
        records = list(reader)
    if not records or any(len(row) != 2 for row in records):
        raise ValueError("Missing or malformed plan rows")
    names, traits = zip(*records)
    if len(set(names)) != 1 or not NAME.fullmatch(names[0]):
        raise ValueError("Use one safe study name in every row")
    validate_traits(traits)
    if not set(selected) <= set(traits):
        raise ValueError("Selected traits missing from the study plan")
    return {"name": names[0], "traits": list(traits)}


def select_traits(table, selected, missing_codes=(), *, audit_only=False):
    """First column = sample ID. By default every other column is quantitative."""
    with table.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"), [])
    traits = selected if selected is not None else header[1:]
    if not header or not traits or len(set(traits)) != len(traits):
        raise ValueError("Expected a TSV with an ID column and distinct trait columns")
    if not audit_only:
        validate_traits(traits)
    if header[0] in traits:
        raise ValueError("The sample ID column cannot be a trait name")
    rows = read_unique(table, "\t", None, traits)
    if any(any(c.isspace() for c in sid) for sid in rows):
        raise ValueError("Sample IDs cannot contain whitespace")
    if any(not math.isfinite(code) for code in missing_codes):
        raise ValueError("Expected finite numeric missing codes")
    for trait in traits:
        retained_codes = set()
        for sid, row in rows.items():
            value = number(row[trait], f"{sid} {trait}")
            if value in missing_codes:
                row[trait] = "NA"
            elif value in (-9, -99, -999):
                retained_codes.add(value)
        if retained_codes:
            print(f"Warning: {trait} keeps {sorted(retained_codes)} as measurements. "
                  "Use --missing-code if they represent missing values.")
        if not audit_only:
            trait_values(rows, rows, trait)
    return traits, rows


def initialize(args, run):
    if run.exists() or run.is_symlink():
        raise FileExistsError(f"Run already exists: {run}. Choose another name.")
    codes = getattr(args, "missing_code", [])
    traits, rows = select_traits(args.table, args.traits, codes)
    plan = read_plan(getattr(args, "study_plan", None), traits)
    size = len(plan["traits"] if plan else traits)
    total = size if args.study_size is None else args.study_size
    if total < size:
        raise ValueError("Study size cannot be smaller than the number of planned traits")
    cfg = load_site(args)
    from workflow.genome_meta import (is_nipponbare_coordinate_system, raw_vcf_chromosomes, read_chrom_map,
                                      read_fasta_chrom_lengths, require_nuclear_chromosomes)
    chrom_map = read_chrom_map(cfg["input"]["chrom_map"])
    if list(chrom_map.values()) != list(range(1, 13)):
        raise ValueError("Expected a chrom_map with 12 ordered rows mapping native names to 1..12")
    lengths = read_fasta_chrom_lengths(cfg["input"]["ref_fasta"], cfg["input"]["chrom_map"])
    require_nuclear_chromosomes(lengths)
    native = {c: name for name, c in chrom_map.items()}
    raw = cfg["input"].get("vcf")
    if raw and Path(raw).is_file():
        # Stage 00 always rechecks the index, including inputs staged after init.
        observed = raw_vcf_chromosomes(raw, chrom_map)
        if observed != native:
            native = observed
            cfg["input"]["vcf_chrom_map"] = str(run / "input/vcf.chrom.mapid")
    cfg["panel_contigs"] = {"clean": native, "keep": native.copy()}
    if cfg["models"].get("ricepilaf", True):
        nb_ok, nb_detail = is_nipponbare_coordinate_system(lengths)
        if not nb_ok:
            raise ValueError(
                f"Reference FASTA chromosome lengths differ from Nipponbare IRGSP-1.0/MSU7 ({nb_detail}). "
                "Pass --no-ricepilaf so non-Nipponbare coordinates are scored with 3D evidence (SuSiE + MAGMA + SnpEff) without misalignment."
            )
    analysis_tag(cfg)
    cfg["pipeline_version"] = VERSION
    cfg["candidate_plan"] = plan
    cfg["traits"].update(primary_trait=traits[0], gwas_traits=traits)
    cfg["consensus"]["study_wide_n_traits"] = total
    cfg.update(project_dir=str(ROOT), output_dir=str(run / "output"), log_dir=str(run / "log"),
               tmpdir=str(run / "tmp"), benchmark_dir=str(run / "benchmarks"),
               env_versions_file=str(run / "Stage00/env_versions.json"))
    cfg["input"]["traits_table"] = str(run / "input/traits.tsv")
    if args.heritability:
        read_heritability(args.heritability, traits)
        cfg["input"]["heritability_table"] = str(run / "input/h2.csv")
    trait_meta = getattr(args, "trait_meta", None)
    if trait_meta:
        from workflow.tables import trait_metadata
        trait_metadata(trait_meta, traits)
        cfg["input"]["trait_meta"] = str(run / "input/trait_meta.tsv")
    if codes:
        cfg["traits"]["missing_codes"] = codes
    if "panel_dir" in cfg:
        from workflow.scripts.stage03.panel import check_panel
        panel = Path(cfg["panel_dir"])
        ids = check_panel(panel, cfg["prefix"], cfg["structure"]["pca_num_pcs"], cfg["models"]["ldblockshow"],
                          chrom_map=chrom_map, contigs=cfg["panel_contigs"], lengths=lengths)
        absent = set(ids) - rows.keys()
        if absent:
            raise ValueError(f"{len(absent)} panel samples absent. Keep their rows with NA phenotypes.")
        print(f"input_rows={len(rows)} panel_samples={len(ids)} excluded_rows={len(rows)-len(ids)}")
        for trait in traits:
            _, observed = trait_values(rows, ids, trait)
            print(f"{trait} n_valid={len(observed)} excluded_observed={excluded_observed(rows, ids, trait)}")
    # Some external tools require simple file paths.
    for value in [ROOT, run, cfg.get("panel_dir", ""), *cfg["input"].values(), *cfg["runtime"].values()]:
        if str(value) and not re.fullmatch(r"[\w./+-]+", str(value)):
            raise ValueError(f"Unsupported tool or working path: {value}")
    run.mkdir(parents=True)
    for folder in ("input", "config", "log", "tmp"):
        (run / folder).mkdir()
    if "vcf_chrom_map" in cfg["input"]:
        with Path(cfg["input"]["vcf_chrom_map"]).open("x") as f:
            for c, name in sorted(native.items()):
                print(name, c, sep="\t", file=f)
    # Freeze only the selected columns. Later edits to the incoming file cannot mix batches.
    with (run / "input/traits.tsv").open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["Taxa", *traits])
        for sid, row in rows.items():
            writer.writerow([sid, *(row[t].strip() for t in traits)])
    if args.heritability:
        shutil.copyfile(args.heritability, run / "input/h2.csv")
    if trait_meta:
        shutil.copyfile(trait_meta, run / "input/trait_meta.tsv")
    (run / "profiles").symlink_to(ROOT / "profiles", target_is_directory=True)
    (run / "config/config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True))
    print(f"{run} | input_rows={len(rows)} traits={len(traits)} study_size={total}")
    print("Selected:", ", ".join(traits))
    print("SuSiE-inf input:", cfg["finemapping"]["input_mode"], "solver:", cfg["finemapping"]["solver"])
    if cfg["models"]["fast3_qtn"]:
        print("Fast3 calibration:", cfg["fast3"]["calibration"])
    print("Enabled:", ", ".join(k for k, v in cfg["models"].items() if v))


def execute(args, run):
    config = run / "config/config.yaml"
    # Hold the same file lock for all steps in this run, including dry runs.
    with config.open("r+") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Another controller is using this run") from exc
        run_step(args, run, config, yaml.safe_load(stream))


def run_step(args, run, config, cfg):
    if cfg.get("pipeline_version") != VERSION:
        raise ValueError("Run version differs from this pipeline. Initialize a new run.")
    if cfg["output_dir"] != str(run / "output") or cfg["project_dir"] != str(ROOT):
        raise ValueError("Run paths changed. Initialize a new run.")
    step = args.step
    if args.local is not None and os.environ.get("SLURM_JOB_ID"):
        allocated = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
        if args.local > allocated:
            raise ValueError(f"--local {args.local} exceeds SLURM_CPUS_PER_TASK={allocated}")
    if "panel_dir" in cfg and step in ("01", "03"):
        raise ValueError("Panel reuse is read-only. Skip stages 01 and 03.")
    resume = bool(getattr(args, "resume", False))
    # Stop before invoking Snakemake if any product of this step already exists,
    # unless performing a read-only --dry-run preview or an explicit --resume recovery.
    out = run / "output"
    if not args.dry_run and not resume:
        patterns = [f"Stage{step}*", f"traits/*/Stage{step}*", f"traits/*/*/Stage{step}*"]
        if step == "12":
            patterns.extend(["AllTraits_Master_*", "AllTraits_Pipeline_*", "AllTraits_Tier_x_*"])
        if step == "14":
            patterns.extend(["AllTraits_Tier_Robustness.*", "AllTraits_Model_Sensitivity.*"])
        for pattern in patterns:
            existing = next(out.glob(pattern), None)
            if existing is not None:
                raise ValueError(f"Stage output exists: {existing}. Use --resume to finish an incomplete step or start a new run.")
    if any((run / ".snakemake/locks").glob("*.lock")):
        raise ValueError("Snakemake holds a lock. Wait for the controller to exit and review its log.")
    if step == "00":
        if args.dry_run:
            raise ValueError("00 is a real environment check. Omit --dry-run.")
        if resume and (any(out.glob("traits/*/*/Stage12_Final_Delivery/run_manifest.json"))
                       or any(out.glob("AllTraits_Master_*"))):
            raise ValueError("Stage 12 delivery already sealed Stage 00 provenance; do not overwrite Stage 00")
        (run / "Stage00").mkdir(exist_ok=resume)
        # Stage 00 runs inside the controller allocation, unlike the later child jobs.
        workers = args.local if args.local is not None else int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
        cmd = [sys.executable, str(ROOT / "env/check_env.py"), str(config),
               "--workers", str(workers), "--out-json", cfg["env_versions_file"]]
        if args.local is not None:
            cmd.append("--local")
        else:
            cmd.append("--check-slurm")
    else:
        if not args.dry_run:
            if not Path(cfg["env_versions_file"]).is_file():
                raise ValueError("Run Stage 00 and check its log first")
            read_preflight(cfg["env_versions_file"], hashlib.sha256(config.read_bytes()).hexdigest(),
                           cfg["models"]["bpea"])
            if step in {"04", "05", "09", "11"}:
                from workflow.scripts.stage03.panel import check_panel
                from workflow.genome_meta import read_chrom_map, read_fasta_chrom_lengths
                actual = {}
                inputs = cfg["input"]
                check_panel(Path(cfg.get("panel_dir", out)), cfg["prefix"],
                            cfg["structure"]["pca_num_pcs"], cfg["models"]["ldblockshow"],
                            chrom_map=read_chrom_map(inputs["chrom_map"]), contigs=actual,
                            lengths=read_fasta_chrom_lengths(inputs["ref_fasta"], inputs["chrom_map"]))
                if actual != cfg["panel_contigs"]:
                    raise ValueError("VCF chromosome names differ from the initialized panel")
        cmd = [cfg["runtime"]["snakemake_bin"], "-s", str(ROOT / "workflow/step.smk"),
               "selected_step", "--scheduler", "greedy", "--config", "step=s" + step]
        if args.local is not None:
            cmd.extend(["--cores", str(args.local)])
        else:
            cmd.extend(["--profile", "profiles/cluster_generic"])
            if cfg["slurm"].get("max_threads"):
                cmd.extend(["--max-threads", str(cfg["slurm"]["max_threads"])])
        if resume and not args.dry_run:
            cmd.append("--rerun-incomplete")
        if args.dry_run:
            cmd.append("--dry-run")
    # Keep Snakemake's source cache inside this run and prepend host_python's bin dir so cluster
    # profile wrappers (e.g. python3 profiles/cluster_generic/submit.py) never fall back to system Python.
    host_py = cfg.get("runtime", {}).get("host_python", "")
    host_bin = os.path.dirname(os.path.abspath(host_py)) if host_py else ""
    cur_path = os.environ.get("PATH", "")
    merged_path = f"{host_bin}{os.pathsep}{cur_path}" if host_bin else cur_path
    env = dict(os.environ, XDG_CACHE_HOME=str(run / "tmp/cache"), PATH=merged_path)
    if host_py:
        env["GWAS_PYTHON"] = host_py
    raise SystemExit(subprocess.run(cmd, cwd=run, env=env).returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    audit = commands.add_parser("audit", help="Review a raw numeric TSV without creating or changing a batch")
    audit.add_argument("table", type=Path)
    audit.add_argument("out", type=Path)
    audit.add_argument("--traits", nargs="+")
    audit.add_argument("--missing-code", type=float, action="append", default=[])
    init = commands.add_parser("init", help="Create runs/NAME from a phenotype TSV")
    init.add_argument("name")
    init.add_argument("table", type=Path)
    init.add_argument("--traits", nargs="+", help="Use only these columns, in order")
    init.add_argument("--missing-code", type=float, action="append", default=[],
                      help="Numeric value to convert to NA in all selected columns. Repeat for more codes.")
    init.add_argument("--study-size", type=int, help="Number of traits for Stage 08 Bonferroni correction")
    init.add_argument("--study-plan", type=Path, help="Stage 13 family TSV (Study, Trait) for all batches")
    init.add_argument("--panel", type=Path, help="Override the site panel containing Stage01 and Stage03")
    init.add_argument("--vcf", type=Path, help="Build a new panel using this indexed VCF")
    init.add_argument("--keep-samples", type=Path, help="Genotype sample list for --vcf")
    default_site = Path(os.environ["GWAS_SITE"]) if os.environ.get("GWAS_SITE") else ROOT / "config/config.yaml"
    init.add_argument("--site", type=Path, default=default_site,
                      help="Site YAML (defaults to $GWAS_SITE or config/config.yaml)")
    init.add_argument("--heritability", type=Path, help="Optional CSV with output_col,H2")
    init.add_argument("--trait-meta", type=Path,
                      help="Optional TSV with Trait and Direction (higher/lower/increasing) frozen for Stage 15")
    init.add_argument("--gemma-mode", choices=("chromosome", "serial"),
                      help="Scan with the same genome-wide kinship per chromosome or in one GEMMA invocation")
    init.add_argument("--magma-mode", choices=("chromosome", "serial"),
                      help="Score by chromosome (default) or in one serial genome-wide run")
    init.add_argument("--finemap-mode", choices=("matched", "wald"),
                      help="Use a common GEMMA null model (default) or compare Wald z with unadjusted LD")
    init.add_argument("--finemap-solver", choices=("profile", "original"),
                      help="Fit the MLE along a variance ratio (default) or run upstream SuSiE-inf")
    init.add_argument("--fast3-qtn", action=argparse.BooleanOptionalAction, default=None,
                      help="Optional Fast3 QTN comparison in a separate batch (default off)")
    init.add_argument("--fast3-calibration", choices=("full", "original"),
                      help="Use all supported ratios (default) or reproduce Fast3 3.0 sampling")
    init.add_argument("--bpea", action=argparse.BooleanOptionalAction, default=None)
    init.add_argument("--ricepilaf", action=argparse.BooleanOptionalAction, default=None,
                      help="Enable RicePilaf 4th dimension (default on for Nipponbare; pass --no-ricepilaf for other rice assemblies)")
    stage = commands.add_parser("step", allow_abbrev=False,
                                help="Run one stage without scheduling earlier or later stages")
    stage.add_argument("name")
    stage.add_argument("step", choices=STEPS)
    stage.add_argument("--dry-run", action="store_true")
    stage.add_argument("--resume", action="store_true",
                       help="Resume an incomplete step with Snakemake --rerun-incomplete (or rerun Stage 00)")
    stage.add_argument("--local", type=int, metavar="CORES", help="Run on this node without Slurm")
    from workflow.scripts.stage15.command import add_options, publish
    add_options(stage)
    study = commands.add_parser("combine", help="Recompute Stage 13 across a complete predeclared study")
    study.add_argument("name", help="Study name from the plan TSV")
    study.add_argument("batches", nargs="+", help="Explicit run names, in any order")
    study.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.command == "audit":
        from workflow.scripts.stage02.phenotype_review import review
        try:
            names,rows = select_traits(args.table, args.traits, args.missing_code, audit_only=True)
            columns = {t:[number(row[t], t) for row in rows.values()] for t in names}
            if not rows:
                raise ValueError("The phenotype table contains no samples")
            args.out.mkdir(parents=True)
            review(args.out, list(rows), columns)
            print(f"Read {len(rows)} samples. Review {args.out}/Trait_Pairs.tsv and Measurement_Review.tsv")
        except (ValueError, OSError, csv.Error) as error:
            parser.error(str(error))
        return
    if args.command == "step" and args.local is not None and args.local < 1:
        parser.error("--local requires a positive number of CPU cores")
    if not all(NAME.fullmatch(n) for n in [args.name, *getattr(args, "batches", [])]):
        parser.error("Unsafe run name")
    run = ROOT / "runs" / args.name
    try:
        if args.command == "init":
            initialize(args, run)
        elif args.command == "combine":
            combine(ROOT, args.name, args.batches, args.workers)
        elif args.step == "15":
            if getattr(args, "resume", False):
                raise ValueError("--resume applies only to stages 00-14; for Stage 15 specify a new --job-name or --out-dir")
            publish(ROOT, args)
        else:
            if any(k.startswith("plot_") for k in vars(args)):
                raise ValueError("Plotting options require step 15")
            execute(args, run)
    except (ValueError, OSError, csv.Error, yaml.YAMLError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
