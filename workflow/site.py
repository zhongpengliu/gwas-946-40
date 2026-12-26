"""Resolve one site's active tools and either a fixed panel or new genotype inputs."""
import math
import os
from pathlib import Path
import re

import yaml

from workflow.models import validate_models


def active_runtime(models):
    keys = ["sif", "singularity_bind", "snakemake_bin", "host_python", "host_plink",
            "conda_sh", "susie_inf_dir"]
    if models.get("ricepilaf", True):
        keys += ["ricepilaf_conda_env", "ricepilaf_dir"]
    if models["blink"] or models["mlmm"]:
        keys += ["blink_rscript", "r_libs_dir"]
    if models["fast3_qtn"] or models["blupmrllm"]:
        keys.append("fast3_conda_env")
    if models["remmax"]:
        keys.append("remmax_conda_env")
    if models["bpea"]:
        keys.append("bpea_bin")
    return keys


def selected_paths(cfg, section, keys, directory):
    paths = {}
    for key in keys:
        value = cfg[section].get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Missing site setting: {section}.{key}")
        if key.endswith("_conda_env") and "/" not in value:
            paths[key] = value
        else:
            # Keep a virtual environment's bin/python link rather than its base interpreter.
            paths[key] = os.path.abspath(directory / Path(value).expanduser())
    return paths


def validate_active_settings(cfg):
    use_rp = cfg["models"].get("ricepilaf", True)
    count_checks = [("gene_prioritization", "top_genes_per_qtl")]
    if use_rp:
        count_checks = [("ricepilaf", "top_n"), ("gene_prioritization", "dim4_ricepilaf_top_n")] + count_checks
    for section, key in count_checks:
        count = cfg[section].get(key)
        if type(count) is not int or count < 1:
            raise ValueError(f"{section}.{key} must be a positive integer")
    if use_rp and cfg["ricepilaf"]["top_n"] < cfg["gene_prioritization"]["dim4_ricepilaf_top_n"]:
        raise ValueError("ricepilaf.top_n cannot be smaller than dim4_ricepilaf_top_n")
    sections = (["ricepilaf"] if use_rp else []) + ["finemapping"]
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
    directory = args.site.absolute().parent
    if cfg.get("site_only") is True:
        # Local deployment settings replace all site values. No inherited paths or queues.
        allowed = {"site_only","runtime","input","prefix","panel_dir","slurm"}
        if cfg.keys()-allowed:
            raise ValueError("site_only accepts only runtime, input, prefix, panel_dir and slurm")
        defaults = yaml.safe_load((Path(__file__).resolve().parents[1]/"config/config.yaml").read_text())
        cfg = {**{k:v for k,v in defaults.items() if k not in allowed}, "slurm":{}, **cfg}
        cfg.pop("site_only")
    if getattr(args, "ricepilaf", None) is not None and isinstance(cfg.get("models"), dict):
        cfg["models"]["ricepilaf"] = args.ricepilaf
    req_sections = ["runtime", "input", "qc", "models", "structure", "traits", "finemapping",
                    "consensus", "gene_prioritization", "slurm"]
    if isinstance(cfg.get("models"), dict) and cfg["models"].get("ricepilaf", True):
        req_sections.append("ricepilaf")
    for key in req_sections:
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
    if getattr(args, "fast3_qtn", None) is not None:
        cfg["models"]["fast3_qtn"] = args.fast3_qtn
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
    engine = cfg["runtime"].get("container_engine","singularity")
    if engine not in ("singularity","apptainer"):
        raise ValueError("runtime.container_engine must be singularity or apptainer")
    keys = active_runtime(cfg["models"])
    if "plot_python" in cfg["runtime"]:
        keys.append("plot_python")
    cfg["runtime"] = selected_paths(cfg, "runtime", keys, directory)
    cfg["runtime"]["container_engine"] = engine
    cfg["runtime"].setdefault("plot_python",cfg["runtime"]["host_python"])
    cfg["input"] = selected_paths(cfg, "input", ["chrom_map", "ref_fasta", "ref_gff3"], directory)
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
        base = Path.cwd() if args.panel else directory
        cfg["panel_dir"] = str((base/Path(panel).expanduser()).resolve())
    return cfg
