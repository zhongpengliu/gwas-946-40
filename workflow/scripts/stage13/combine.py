"""Pool completed batches from one fixed panel. Only named runs are opened."""
import csv
import hashlib

import yaml

from workflow.models import VERSION, analysis_tag
from workflow.scripts.stage02.align_curated_phenotypes import validate_traits
from workflow.scripts.stage12.finalize_master_and_manifest import read_preflight
from workflow.scripts.stage13.candidate_review import (
    COVERAGE, FIELDS, read_batch, summarize, write_table,
)


def shared_settings(cfg):
    """Compare the analysis settings, excluding only per-run files and the chosen columns."""
    settings = dict(cfg)
    for key in ("output_dir", "log_dir", "tmpdir", "benchmark_dir", "env_versions_file"):
        settings.pop(key, None)
    # Queue selection and billing do not change the statistical settings.
    settings["slurm"] = {"max_threads": cfg["slurm"].get("max_threads")}
    settings["traits"] = {k: v for k, v in cfg["traits"].items() if k not in ("gwas_traits", "primary_trait")}
    settings["input"] = {k: v for k, v in cfg["input"].items()
                         if k not in ("traits_table", "heritability_table", "trait_meta", "vcf", "keep_samples_list")}
    # A batch building the panel can be combined with batches reusing that exact output.
    settings["panel_dir"] = cfg.get("panel_dir", cfg["output_dir"])
    return settings


def verify_table(path, fields, rows):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, []) != fields or list(reader) != [[str(row[f]) for f in fields] for row in rows]:
            raise ValueError(f"Stage 13 table differs from source data: {path}")


def combine(project, name, batches, workers):
    destination = project / "studies" / name
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(f"Study output exists: {destination}")
    if len(set(batches)) != len(batches):
        raise ValueError("Duplicate batch")
    if workers < 1 or len(batches) < 2:
        raise ValueError("Specify at least two batches and a positive worker count")
    reference = None
    groups = {}
    for batch in batches:
        run = project / "runs" / batch
        config = run / "config/config.yaml"
        cfg = yaml.safe_load(config.read_text())
        if (run.is_symlink() or cfg.get("pipeline_version") != VERSION or cfg["project_dir"] != str(project)
                or cfg["output_dir"] != str(run / "output")):
            raise ValueError(f"Run path or version mismatch: {batch}")
        snapshot = run / "Stage00/env_versions.json"
        if cfg.get("env_versions_file") != str(snapshot) or snapshot.is_symlink() or not snapshot.is_file():
            raise ValueError(f"Missing or foreign Stage 00 record: {batch}")
        preflight = read_preflight(snapshot, hashlib.sha256(config.read_bytes()).hexdigest(), cfg["models"]["bpea"])
        plan = cfg.get("candidate_plan")
        settings = shared_settings(cfg)
        settings["git_commit"] = preflight.get("git_commit")
        if preflight.get("git_modified"):
            raise ValueError(f"Modified code at Stage 00: {batch}")
        if not plan or plan["name"] != name or (reference is not None and reference != settings):
            raise ValueError(f"Study plan, panel or analysis settings mismatch: {batch}")
        reference = settings
        validate_traits(plan["traits"])
        traits = cfg["traits"]["gwas_traits"]
        validate_traits(traits)
        if groups.keys() & set(traits):
            raise ValueError(f"Duplicate traits: {sorted(groups.keys() & set(traits))}")
        size = cfg["consensus"]["study_wide_n_traits"]
        mode = cfg["finemapping"]["input_mode"]
        current = read_batch(run / "output/traits", analysis_tag(cfg), traits, batch, workers, mode)
        rows, coverage = summarize(current, plan, size, mode)
        base = run / "output/Stage13_Candidates"
        verify_table(base / "Candidates.tsv", FIELDS, rows)
        verify_table(base / "Trait_Coverage.tsv", COVERAGE, coverage)
        groups.update(current)

    missing = set(plan["traits"]) - groups.keys()
    if missing:
        raise ValueError(f"Study missing traits: {sorted(missing)}")
    # The raw test P values still come from Stage 11, never from a batch q-value.
    rows, coverage = summarize(groups, plan, size, mode)
    destination.mkdir(parents=True)
    out = destination / "Stage13_Candidates"
    write_table(out / "Candidates.tsv", FIELDS, rows)
    write_table(out / "Trait_Coverage.tsv", COVERAGE, coverage)
    print(f"{out} | {len(groups)} traits, {len(rows)} planned contrasts, "
          f"{sum(r['N_Estimable'] for r in coverage)} estimable")
