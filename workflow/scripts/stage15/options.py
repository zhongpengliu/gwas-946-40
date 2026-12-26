"""Plot selections are based on the current batch order, never on a fixed list."""
import math
import re
from dataclasses import dataclass, fields
from pathlib import Path

from workflow.genome_meta import parse_rice_chrom


def items(value):
    parts = value if isinstance(value, list) else str(value).split(",")
    return [str(v).strip() for v in parts]


def select_traits(value, names):
    if value is None or (value == "ALL" and value not in names):
        return list(names)
    selected = []
    for part in items(value):
        if part in names:
            selected.append(part)
        elif re.fullmatch(r"\d+(-\d+)?", part):
            index = list(map(int, part.split("-")))
            if not 1 <= index[0] <= index[-1] <= len(names):
                raise ValueError(f"Trait index out of range: {part}")
            selected.extend(names[index[0]-1:index[-1]])
        else:
            raise ValueError(f"Unknown trait: {part}")
    if not selected or len(set(selected)) != len(selected):
        raise ValueError("Select distinct traits")
    return selected


MODULES = ("phenotype", "manhattan", "grid", "model_compare", "locus", "gene", "landscape",
           "correlation", "effects", "differentiation", "pyramiding", "stacking", "audit", "tables",
           "catalog", "forest", "panels", "supplement")


@dataclass
class Choices:
    traits: list
    compare_models: list
    model: str = "gemma_lmm"
    plots: str = "all"
    formats: str = "png,pdf"
    tiers: str = "1,2,3"
    dpi: int = 300
    max_labels: int = 10
    grid_cols: int = 0
    auto_top_loci: int = 1
    window_kb: int = 150
    locus_anchor: str = "local"
    transcript_view: str = "both"
    label_style: str = "compact"
    tier_label_mins: str = "4,4.8,6,7"
    label_min_mlogp: float = None
    pin_labels: str = ""
    forest_snps: str = ""
    detail_genes: str = ""
    y_break: str = "auto"
    loci: str = ""
    hide_interchr_ld: bool = False
    all_known_genes: bool = False
    no_labels: bool = False
    no_known_genes: bool = False
    no_candidate_labels: bool = False
    known_genes: Path = None
    sample_info: Path = None
    trait_meta: Path = None
    marker_plan: Path = None
    higher: str = ""
    lower: str = ""
    all_loci: bool = False


def subset(raw, allowed, key):
    chosen = items(raw)
    if not chosen or not set(chosen) <= set(allowed) or len(set(chosen)) != len(chosen):
        raise ValueError(f"Invalid or repeated {key}: {raw}. Choose from {', '.join(allowed)}")
    return chosen


def nonnegative(raw):
    if type(raw) not in (int, float, str):
        raise ValueError(f"Expected a number: {raw}")
    value = float(raw)
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Expected a finite nonnegative value: {raw}")
    return value


def custom_loci(raw, names, default_kb, chrom_map=None):
    if not raw:
        return []
    from .genome import LENGTH
    result = []
    for entry in raw if isinstance(raw, list) else items(raw):
        if isinstance(entry, dict):
            if not {"chr", "pos"} <= entry.keys() or set(entry)-{"trait", "chr", "pos", "window_kb", "label"}:
                raise ValueError(f"Invalid locus: {entry}")
            if "trait" in entry and (not isinstance(entry["trait"], str) or not entry["trait"]):
                raise ValueError(f"Expected a trait name in locus: {entry}")
            selected = [entry["trait"]] if "trait" in entry else names
            parts = [str(entry[k]) for k in ("chr", "pos", "window_kb") if k in entry]
        else:
            parts = str(entry).split(":")
            is_trait = len(parts) > 2 and parts[0] in names
            if (is_trait and len(parts) == 3 and parse_rice_chrom(parts[0], chrom_map)
                    and parts[1].isdigit() and 1 <= int(parts[1]) <= 12):
                raise ValueError(f"Ambiguous locus {entry}. Use 2:3:120 for all traits or Chr2:Chr3:120 for one")
            if is_trait and len(parts) == 3 and parts[1].isdigit() and int(parts[1]) > 12:
                is_trait = not parse_rice_chrom(parts[0], chrom_map)
            selected = [parts.pop(0)] if is_trait else names
        if len(parts) not in (2, 3) or not set(selected) <= set(names):
            raise ValueError(f"Use [Trait:]Chr:Position[:kb]: {entry}")
        chrom = parse_rice_chrom(parts[0], chrom_map)
        bp = int(parts[1])
        kb = int(parts[2]) if len(parts) == 3 else default_kb
        if chrom is None or not 1 <= bp <= LENGTH[chrom] or kb <= 0:
            raise ValueError(f"Invalid rice locus: {entry}")
        result.extend((t, chrom, bp, kb) for t in selected)
    if len(set(result)) != len(result):
        raise ValueError("Repeated custom locus")
    return result


def choices(raw, names, enabled, chrom_map=None):
    unknown = set(raw) - {f.name for f in fields(Choices)}
    if unknown:
        raise ValueError(f"Unknown Stage 15 settings: {sorted(unknown)}")
    opts = Choices(**{"traits": None, "compare_models": enabled, **raw})
    opts.traits = select_traits(opts.traits, names)
    opts.formats = subset(opts.formats, ["png", "pdf", "svg", "tif", "tiff", "jpg", "jpeg"], "formats")
    opts.tiers = [int(x) for x in subset(opts.tiers, ["1", "2", "3"], "tiers")]
    opts.plots = list(MODULES) if opts.plots == "all" else subset(opts.plots, MODULES, "plots")
    aliases = {"gemma": "gemma_lmm", "rmvp": "rmvp_mlm"}
    if not isinstance(opts.model, str):
        raise ValueError("Expected a single primary model")
    opts.model = aliases.get(opts.model, opts.model)
    opts.compare_models = [aliases.get(m, m) for m in items(opts.compare_models)]
    opts.compare_models = subset(opts.compare_models, enabled, "compare_models")
    for key, modules in (("forest_snps", {"forest","panels"}), ("detail_genes", {"gene","panels"})):
        raw_ids = getattr(opts,key)
        ids = items(raw_ids) if raw_ids else []
        if len(ids) != len(set(ids)) or any(not s or re.search(r"\s",s) for s in ids):
            raise ValueError(f"Expected distinct nonempty IDs in {key}")
        if ids and not modules.intersection(opts.plots):
            raise ValueError(f"{key} requires one of {sorted(modules)}")
        setattr(opts,key,ids)
    if opts.transcript_view not in ("primary", "union", "both"):
        raise ValueError("Choose primary, union or both for gene models")
    if opts.locus_anchor not in ("local", "model"):
        raise ValueError("Choose local or model for the LD anchor")
    if opts.model not in enabled or opts.label_style not in ("compact", "number"):
        raise ValueError("Select an enabled model and compact or number labels")
    for k in ("dpi", "max_labels", "grid_cols", "auto_top_loci", "window_kb"):
        value = getattr(opts, k)
        if type(value) is not int or value < (1 if k in ("dpi", "window_kb") else 0):
            raise ValueError(f"Invalid {k}: {value}")
    for name in ("no_labels", "no_known_genes", "all_known_genes", "hide_interchr_ld", "all_loci",
                 "no_candidate_labels"):
        if type(getattr(opts, name)) is not bool:
            raise ValueError(f"Expected boolean {name}")
    if str(opts.y_break).lower() in ("false", "off", "0"):
        opts.y_break = "off"
    elif opts.y_break != "auto":
        opts.y_break = nonnegative(opts.y_break)
        if not opts.y_break:
            raise ValueError("Use off or a positive y_break")
    floors = [nonnegative(v) for v in items(opts.tier_label_mins)]
    if opts.label_min_mlogp is not None:
        if "tier_label_mins" in raw:
            raise ValueError("Specify one kind of label threshold")
        v = nonnegative(opts.label_min_mlogp)
        floors = [max(0, v - 0.5), v, v + 1.2, v + 2.5]
    if len(floors) not in (3, 4):
        raise ValueError("Expected three or four tier label thresholds")
    if len(floors) == 3:
        floors.append(7.)
    opts.mins = tuple(floors)
    opts.pin_labels = items(opts.pin_labels) if opts.pin_labels else []
    if any(not p for p in opts.pin_labels):
        raise ValueError("Empty pin label")
    opts.locus_labels = {}
    if isinstance(opts.loci, list):
        for d in opts.loci:
            if isinstance(d, dict) and d.get("label"):
                for spec in custom_loci([d], opts.traits, opts.window_kb, chrom_map):
                    opts.locus_labels[spec] = str(d["label"])
    opts.loci = custom_loci(opts.loci, opts.traits, opts.window_kb, chrom_map)
    opts.higher = subset(opts.higher, opts.traits, "higher") if opts.higher else []
    opts.lower = subset(opts.lower, opts.traits, "lower") if opts.lower else []
    if set(opts.higher) & set(opts.lower):
        raise ValueError("Conflicting trait directions")
    return opts
