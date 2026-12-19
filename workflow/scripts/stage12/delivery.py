"""Shared Stage 12 checks for one configuration, one panel and one set of traits."""
import hashlib
import json
import math
from pathlib import Path

import yaml

from workflow.tables import table
from workflow.models import MAGMA_MIN_N, SINGLE_LOCUS, VERSION, analysis_tag, validate_models

GATE = "Lambda_Gate(0.85-1.15)"
TIERS = ("Tier 1", "Tier 2", "Tier 3")


def effective_digest(cfg):
    active = dict(cfg, downstream_tag=analysis_tag(cfg), use_bpea=cfg["models"]["bpea"])
    for key in ("env_versions_file", "step"):
        active.pop(key, None)
    return hashlib.sha256(json.dumps(active, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def batch_settings(path):
    path = Path(path).resolve()
    data = path.read_bytes()
    cfg = yaml.safe_load(data)
    validate_models(cfg)
    if cfg.get("pipeline_version", VERSION) != VERSION:
        raise ValueError("Pipeline version mismatch")
    traits = cfg["traits"]["gwas_traits"]
    if not traits or len(set(traits)) != len(traits):
        raise ValueError("Expected distinct batch traits")
    consensus = cfg["consensus"]
    identity = {
        "pipeline_version": VERSION,
        "batch_traits": traits,
        "candidate_plan": cfg.get("candidate_plan"),
        "magma_mode": cfg["magma"]["mode"],
        "gemma_mode": cfg["gemma"]["mode"],
        "magma_source_model": cfg["magma"]["source_model"],
        "random_seed": cfg["random_seed"],
        "susie_coverage": cfg["finemapping"]["coverage"],
        "enabled_models": sorted(name for name, enabled in cfg["models"].items() if enabled),
        "susie_source_model": cfg["finemapping"]["susie_source_model"],
        "study_wide_n_traits": consensus.get("study_wide_n_traits", len(traits)),
        "study_wide_primary_model": consensus["study_wide_primary_model"],
        "tier1_min_lead_r2": consensus["tier1_min_lead_r2"],
        "downstream_tag": analysis_tag(cfg),
        "use_bpea": cfg["models"]["bpea"],
        "config_path": str(path),
        "config_sha256": hashlib.sha256(data).hexdigest(),
        "effective_config_sha256": effective_digest(cfg),
    }
    return cfg, identity


def read_single_locus(path, cfg, panel_m):
    """Retain warnings and invalid counts even for traits with zero QTLs."""
    traits = cfg["traits"]["gwas_traits"]
    models = [m for m in SINGLE_LOCUS if cfg["models"][m]]
    counts = ["N_SNPs_Tested", "Expected_M", "Expected_Tested_M", "N_Raw", "N_Invalid"]
    _, data = table(path, ["Trait", "Model", "Count_Match", GATE, "Lambda_GC", *counts])
    qc = {t: {} for t in traits}
    for row in data:
        tr, model = row["Trait"], row["Model"]
        if tr not in qc or model not in models or model in qc[tr]:
            raise ValueError(f"Duplicate or unexpected Stage 04 QC: {tr} {model}")
        tested, markers, expected, raw, invalid = (int(row[k]) for k in counts)
        count_gate = "PASS" if tested == raw == expected else "WARN_COUNT"
        lam = float(row["Lambda_GC"])
        # Stage 04 decides the gate before rounding the reported lambda to five decimals.
        near_cut = lam in (.85, 1.15)
        if (not 0 < tested <= raw <= markers or not 0 < expected <= markers or markers != panel_m
                or invalid != raw - tested or row["Count_Match"] != count_gate
                or not math.isfinite(lam) or lam < 0 or row[GATE] not in ("PASS", "WARN_LAMBDA")
                or (not near_cut and (row[GATE] == "PASS") != (.85 <= lam <= 1.15))):
            raise ValueError(f"Inconsistent Stage 04 counts or lambda: {tr} {model}")
        analyzed = row.get("N_Analyzed", "NA")
        qc[tr][model] = {**{k: int(row[k]) for k in counts}, "Lambda_GC": lam,
                         "N_Analyzed": int(analyzed) if analyzed != "NA" else None,
                         "Count_Match": count_gate, "Lambda_Gate": row[GATE]}
    if any(set(records) != set(models) for records in qc.values()):
        raise ValueError("Incomplete model-by-trait Stage 04 quality control")
    return qc


def validate_counts(qc, phenotype, trait, qtls, scans):
    panel_n = qc["n_samples"]
    observed = phenotype["phenotype_qc_by_trait"][trait]["n_valid"]
    if (type(observed) is not int or not MAGMA_MIN_N <= observed <= panel_n or
            phenotype.get("n_samples", panel_n) != panel_n):
        raise ValueError(f"Stage 01 and Stage 02 sample counts disagree: {trait}")
    for model, scan in scans.items():
        if scan["N_Analyzed"] not in (None, observed):
            raise ValueError(f"Stage 04 sample count mismatch: {trait} {model}")
    for row in qtls:
        if int(row["N_Pheno"]) != observed or not 0 <= int(row["N_Called_Pheno"]) <= observed:
            raise ValueError(f"Stage 08 sample counts disagree with Stage 02: {trait}")


def delivery_counts(qtls, genes):
    ids, pairs = set(), set()
    counts = dict.fromkeys(TIERS, 0)
    for row in qtls:
        qid, tier = row["QTL_ID"], row["Evidence_Tier"]
        if not qid or qid in ids or tier not in counts:
            raise ValueError(f"Invalid or duplicate QTL: {qid} {tier}")
        ids.add(qid)
        counts[tier] += 1
    for row in genes:
        pair = row["QTL_ID"], row["Gene_ID"]
        if pair[0] not in ids or not pair[1] or pair in pairs:
            raise ValueError(f"Unmatched or duplicate candidate: {pair}")
        pairs.add(pair)
    return {"qtl_tier_counts": counts, "n_top_genes": len(genes)}
