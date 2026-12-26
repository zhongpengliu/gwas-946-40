"""One Stage 15 job reads finished tables, then stops. It never invokes upstream rules."""
import argparse
import fcntl
import os
import re
import sys
from pathlib import Path

import yaml

from workflow.models import SINGLE_LOCUS
from .options import choices, MODULES
from .source import configuration


def add_options(parser):
    group = parser.add_argument_group("Stage 15 only")
    def option(key, **kwargs):
        group.add_argument("--"+key, dest="plot_"+key.replace("-", "_"), default=argparse.SUPPRESS, **kwargs)

    option("source-run", type=Path, help="Read a completed batch in place, including v4.4.0 and v4.5.0")
    option("out-dir", type=Path, help="A new folder outside the input batch")
    option("job-name", help="New directory name in figures/")
    option("version", choices=("no_bpea", "with_bpea"), help="Check the source mode")
    option("config", type=Path, help="Optional figure settings YAML")
    option("list-traits", action="store_true")
    option("plots", help="all or a comma-separated selection of " + ", ".join(MODULES))
    option("traits", help="Column names or one-based positions and ranges")
    for key in ("tiers", "formats", "model", "compare-models", "label-style", "tier-label-mins",
                "pin-labels", "y-break", "loci", "higher", "lower", "forest-snps", "detail-genes"):
        option(key)
    for key in ("threads", "max-labels", "grid-cols", "auto-top-loci", "window-kb", "dpi"):
        option(key, type=int)
    for key in ("known-genes", "sample-info", "trait-meta", "marker-plan", "site"):
        option(key, type=Path)
    for key in ("hide-interchr-ld", "no-known-genes", "no-labels", "all-known-genes", "all-loci",
                "no-candidate-labels"):
        option(key, action="store_true")
    option("label-min-mlogp", type=float)
    option("transcript-view", choices=("primary","union","both"))
    option("locus-anchor", choices=("local", "model"),
           help="LD for automatic windows uses the local peak (v2) or the Manhattan model peak")


def settings(args):
    options = {k[5:]: v for k, v in vars(args).items() if k.startswith("plot_")}
    config = options.pop("config", None)
    if config:
        supplied = yaml.safe_load(config.read_text(encoding="utf-8"))
        if (not isinstance(supplied, dict) or not all(isinstance(k, str) for k in supplied)
                or set(supplied) & {"source_run", "out_dir", "list_traits"}):
            raise ValueError("Invalid plot configuration. Set input/output paths on the command line.")
        for key in ("known_genes", "sample_info", "trait_meta", "marker_plan"):
            if key in supplied:
                if not isinstance(supplied[key], str) or not supplied[key].strip():
                    raise ValueError(f"Invalid plot configuration. Expected a path for {key}")
                supplied[key] = config.parent / Path(supplied[key]).expanduser()
        if "label_min_mlogp" in options:
            supplied.pop("tier_label_mins", None)
        if "tier_label_mins" in options:
            supplied.pop("label_min_mlogp", None)
        options = {**supplied, **options}
    return options


def cpu_limit(local, options):
    threads = options.pop("threads", None)
    allocated = int(os.environ.get("SLURM_CPUS_PER_TASK", 1)) if os.environ.get("SLURM_JOB_ID") else None
    if local is not None and threads is not None and local != threads:
        raise ValueError("Use either --threads or --local")
    count = threads if threads is not None else (local or allocated or 1)
    if type(count) is not int or count < 1 or (allocated is not None and count > allocated):
        raise ValueError("Invalid worker count or exceeds SLURM_CPUS_PER_TASK")
    return count


def _is_panel_dir(panel):
    return panel.name == "panel" or panel.name.startswith("panel_")


def panel_defaults(cfg):
    """A fixed reference may ship optional tables in annotation/ next to its panel directory."""
    defaults = {}
    panel_raw = cfg.get("panel_dir", "")
    if panel_raw:
        panel = Path(panel_raw)
        if _is_panel_dir(panel):
            directory = panel.parent / "annotation"
            for k, fname in (("sample_info", "samples.tsv"), ("known_genes", "known_genes.tsv")):
                cand = directory / fname
                if cand.is_file():
                    defaults[k] = cand
    meta = cfg.get("input", {}).get("trait_meta")
    if meta:  # A missing frozen table must not silently erase declared directions.
        defaults["trait_meta"] = Path(meta)
    return defaults


def validate_destination(dest, source, panel):
    protected = [source, panel]
    if _is_panel_dir(panel):
        protected.append(panel.parent / "annotation")
    if any(dest.resolve().is_relative_to(p.resolve()) for p in protected):
        raise ValueError("Write figures outside the input batch, genotype panel and annotation directory")


def publish(root, args):
    raw = settings(args)
    site_override = raw.pop("site", None)
    source = raw.pop("source_run", root/"runs"/args.name).expanduser().resolve()
    job = raw.pop("job_name", args.name)
    if not isinstance(job, str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,99}", job):
        raise ValueError("Unsafe job name")
    dest = raw.pop("out_dir", root/"figures"/job).expanduser()
    listing = raw.pop("list_traits", False)
    if not listing and (dest.exists() or dest.is_symlink()):
        raise FileExistsError(f"Figure output exists: {dest}. Choose a new job name.")
    if not source.is_dir():
        raise ValueError(f"Missing source batch: {source}")
    cfg, digest, preflight = configuration(source)
    validate_destination(dest, source, Path(cfg.get("panel_dir", source/"output")))
    version = "with_bpea" if cfg["models"]["bpea"] else "no_bpea"
    if raw.pop("version", version) != version:
        raise ValueError("Requested BPEA mode differs from the source")
    # The current initialized batch can use its own plot_python.
    # An archive passed via --source-run NEVER chooses an executable for the caller,
    # unless the caller explicitly provides a trusted local --site file.
    interpreter = None
    if site_override is not None and not os.environ.get("GWAS_STAGE15_REEXEC"):
        site_cfg = yaml.safe_load(site_override.read_text(encoding="utf-8")) or {}
        raw_interp = (site_cfg.get("runtime") or {}).get("plot_python")
        if raw_interp:
            interpreter = os.path.abspath(site_override.absolute().parent / Path(raw_interp).expanduser())
    elif not hasattr(args, "plot_source_run"):
        interpreter = cfg.get("runtime", {}).get("plot_python")
    if not listing and interpreter and os.path.abspath(sys.executable) != interpreter:
        if not Path(interpreter).is_absolute() or not os.access(interpreter, os.X_OK):
            raise ValueError(f"Unavailable plot_python: {interpreter}")
        # Pass the validated batch explicitly and mark re-exec so we never loop.
        os.environ["GWAS_STAGE15_REEXEC"] = "1"
        extra = [] if hasattr(args, "plot_source_run") else ["--source-run", str(source)]
        os.execv(interpreter, [interpreter, str(root/"gwas.py"), *sys.argv[1:], *extra])
    workers = cpu_limit(args.local, raw)
    # Limit inner math libraries before parsing coordinates or importing NumPy.
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"
    from workflow.genome_meta import read_chrom_map
    from .genome import configure_source_geometry
    inputs = cfg.get("input", {})
    prefix = Path(cfg.get("panel_dir", source/"output"))/"Stage01_GenotypeQC"/(cfg["prefix"] + ".final_clean")
    if not listing:
        configure_source_geometry(prefix, inputs.get("ref_fasta"), inputs.get("chrom_map"))
    enabled = [m for m in SINGLE_LOCUS if cfg["models"][m]]
    names = cfg["traits"]["gwas_traits"]
    opts = choices({**panel_defaults(cfg), **raw}, names, enabled, read_chrom_map(inputs.get("chrom_map")))
    if listing:
        print("Index\tTrait")
        for i, trait in enumerate(names, 1):
            print(i, trait, sep="\t")
        return
    print(f"[Stage 15] {source}  ->  {dest.resolve()}  workers={workers}", flush=True)
    from .render import render
    cfg_file = source / "config/config.yaml"
    with cfg_file.open("r") as lock_stream:
        try:
            fcntl.flock(lock_stream, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Another controller holds an exclusive lock on this run") from exc
        render(source, cfg, digest, preflight, opts, dest.resolve(), workers, args.dry_run)
