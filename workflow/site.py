"""Resolve one site's active tools and either a fixed panel or new genotype inputs."""
import math
from pathlib import Path
import re

import yaml

from workflow.models import validate_models


def active_runtime(models):
    keys = ["sif", "singularity_bind", "snakemake_bin", "host_python", "host_plink",
            "conda_sh", "ricepilaf_conda_env", "ricepilaf_dir", "susie_inf_dir"]
    if models["blink"]:
        keys += ["blink_rscript", "r_libs_dir"]
    if models["fast3_qtn"] or models["blupmrllm"]:
        keys.append("fast3_conda_env")
    if models["remmax"]:
        keys.append("remmax_conda_env")
    if models["bpea"]:
        keys.append("bpea_bin")
    return keys


def selected_paths(cfg, section, keys):
    paths = {}
    for key in keys:
        value = cfg[section].get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Missing site setting: {section}.{key}")
        paths[key] = str(Path(value).expanduser()) if value.startswith("~/") else value
    return paths


def validate_active_settings(cfg):
    for section, key in (("ricepilaf", "top_n"), ("gene_prioritization", "dim4_ricepilaf_top_n"),
                         ("gene_prioritization", "top_genes_per_qtl")):
        count = cfg[section].get(key)
        if type(count) is not int or count < 1:
            raise ValueError(f"{section}.{key} must be a positive integer")
    if cfg["ricepilaf"]["top_n"] < cfg["gene_prioritization"]["dim4_ricepilaf_top_n"]:
        raise ValueError("ricepilaf.top_n cannot be smaller than dim4_ricepilaf_top_n")
    sections = ["ricepilaf", "finemapping"]
    for model, section in (("fast3_qtn", "fast3"), ("blupmrllm", "blupmrllm"),
                           ("bpea", "bpea"), ("remmax", "remmax")):
        if cfg["models"][model]:
            sections.append(section)
    for section in sections:
        if not isinstance(cfg.get(section), dict):
            raise ValueError(f"Missing enabled model settings: {section}")
        threads = cfg[section].get("n_threads")
        if type(threads) is not int or threads < 1:
            raise ValueError(f"{section}.n_threads must be a positive integer")
    for section, key in (("fast3", "svmlod"), ("blupmrllm", "cri_lod")):
        if section in sections:
            lod = cfg[section].get(key)
            if type(lod) not in (float, int) or not math.isfinite(lod) or lod <= 0:
                raise ValueError(f"{section}.{key} must be a positive number")


def load_site(args):
    cfg = yaml.safe_load(args.site.read_text())
    if not isinstance(cfg, dict):
        raise ValueError("Expected a YAML site configuration")
    for key in ("runtime", "input", "qc", "models", "structure", "traits", "finemapping",
                "consensus", "gene_prioritization", "ricepilaf", "slurm"):
        if not isinstance(cfg.get(key), dict):
            raise ValueError(f"Missing or invalid site section: {key}")
    if not isinstance(cfg.get("prefix"), str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", cfg["prefix"]):
        raise ValueError("Use a filename prefix without directory components for the genotype panel")
    if "use_bpea" in cfg:
        raise ValueError("Use models.bpea or --bpea/--no-bpea")
    if args.bpea is not None:
        cfg["models"]["bpea"] = args.bpea
    if getattr(args, "finemap_mode", None) is not None:
        cfg["finemapping"]["input_mode"] = args.finemap_mode
    if getattr(args, "finemap_solver", None) is not None:
        cfg["finemapping"]["solver"] = args.finemap_solver
    if getattr(args, "fast3_calibration", None) is not None:
        if not cfg["models"].get("fast3_qtn") or not isinstance(cfg.get("fast3"), dict):
            raise ValueError("Fast3 calibration requires an enabled Fast3 model and settings")
        cfg["fast3"]["calibration"] = args.fast3_calibration
    for tool in ("gemma", "magma"):
        mode = getattr(args, f"{tool}_mode", None)
        if mode is not None:
            if not isinstance(cfg.setdefault(tool, {}), dict):
                raise ValueError(f"Invalid {tool} settings")
            cfg[tool]["mode"] = mode
    validate_models(cfg)
    validate_active_settings(cfg)
    limit = cfg["slurm"].get("max_threads")
    if limit is not None and (type(limit) is not int or limit < 1):
        raise ValueError("slurm.max_threads must be a positive integer or null")
    cfg["runtime"] = selected_paths(cfg, "runtime", active_runtime(cfg["models"]))
    cfg["input"] = selected_paths(cfg, "input", ["chrom_map", "ref_fasta", "ref_gff3"])
    vcf = getattr(args, "vcf", None)
    keep = getattr(args, "keep_samples", None)
    if vcf or keep:
        if args.panel or not (vcf and keep):
            raise ValueError("Use --vcf and --keep-samples together, without --panel")
        cfg.pop("panel_dir", None)
        cfg["input"].update(vcf=str(vcf.expanduser().resolve()), keep_samples_list=str(keep.expanduser().resolve()))
    else:
        panel = args.panel or cfg.get("panel_dir")
        if not panel:
            raise ValueError("Specify --panel or build with --vcf and --keep-samples")
        cfg["panel_dir"] = str(Path(panel).expanduser().resolve())
    return cfg
