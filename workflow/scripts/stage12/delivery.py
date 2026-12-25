"""Shared Stage 12 checks for one configuration, one panel and one set of traits."""
import hashlib
import json
import math
from pathlib import Path

import yaml

from workflow.tables import table
from workflow.models import MAGMA_MIN_N, SINGLE_LOCUS, VERSION, V46_SOURCES, Z_LD_LIMIT, analysis_tag, validate_models

GATE = "Lambda_Gate(0.85-1.15)"
TIERS = ("Tier 1", "Tier 2", "Tier 3")
VARIANCE_BOUNDS = {"SIGMA_FLOOR", "SIGMA_CEILING", "TAU_CEILING"}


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
    return cfg, manifest_identity(cfg, path, hashlib.sha256(data).hexdigest())


def manifest_identity(cfg, path, digest):
    """The source version is checked by the caller before comparing a saved delivery."""
    traits = cfg["traits"]["gwas_traits"]
    consensus = cfg["consensus"]
    return {
        "pipeline_version": cfg.get("pipeline_version", VERSION),
        "batch_traits": traits,
        "candidate_plan": cfg.get("candidate_plan"),
        "magma_mode": cfg["magma"]["mode"],
        "gemma_mode": cfg["gemma"]["mode"],
        "magma_source_model": cfg["magma"]["source_model"],
        "random_seed": cfg["random_seed"],
        "susie_coverage": cfg["finemapping"]["coverage"],
        "susie_input": cfg["finemapping"]["input_mode"],
        **({"susie_solver": cfg["finemapping"].get("solver","profile")}
           if cfg.get("pipeline_version", VERSION) in V46_SOURCES else {}),
        "enabled_models": sorted(name for name, enabled in cfg["models"].items() if enabled),
        "susie_source_model": cfg["finemapping"]["susie_source_model"],
        "study_wide_n_traits": consensus.get("study_wide_n_traits", len(traits)),
        "study_wide_primary_model": consensus["study_wide_primary_model"],
        "tier1_min_lead_r2": consensus["tier1_min_lead_r2"],
        "downstream_tag": analysis_tag(cfg),
        "use_bpea": cfg["models"]["bpea"],
        "config_path": str(path),
        "config_sha256": digest,
        "effective_config_sha256": effective_digest(cfg),
    }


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


def window_notes(meta, settings):
    """Interpret the existing SuSiE-inf fit without filtering or reweighting any marker."""
    status, p = meta.get("status"), meta.get("n_snps")
    if (type(p) is not int or p < 0 or meta.get("converged") is not (status == "OK")
            or status not in ("OK", "NOT_CONVERGED", "EMPTY_REGION", "TOO_FEW_SNPS")
            or (status in ("OK", "NOT_CONVERGED")) != (p >= 2)
            or (status == "EMPTY_REGION" and p != 0)):
        raise ValueError("Invalid SuSiE fit status or marker count")
    if meta.get("solver", "original") != settings.get("solver", "original"):
        raise ValueError("SuSiE solver differs from run settings")
    if p < 2:
        return [status]
    ratio = meta.get("z_ld_ratio")
    if type(ratio) not in (float, int) or not math.isfinite(ratio) or ratio < 0:
        raise ValueError("Missing or invalid SuSiE z and LD diagnostic")
    notes = [] if status == "OK" else [status]
    if ratio > Z_LD_LIMIT:
        notes.append("Z_LD_MISMATCH")
    warnings = meta.get("solver_warnings")
    if not isinstance(warnings, list) or any(not isinstance(w, str) or not w.strip() for w in warnings):
        raise ValueError("Missing or invalid SuSiE warning record")
    if warnings:
        notes.append("SOLVER_WARNING")
    if status == "OK" and meta.get("solver") == "profile":
        from workflow.scripts.stage09.variance_profile import MAX_SWEEPS, PROFILE_TOL, SCORE_LIMIT, STABLE_SWEEPS
        d = meta.get("solver_diagnostics", {})
        if (not isinstance(d, dict) or warnings
                or not STABLE_SWEEPS <= d.get("stable_sweeps", 0) <= d.get("iterations", 0) <= MAX_SWEEPS
                or not 0 <= d.get("pip_delta", 1) < PROFILE_TOL
                or not 0 <= d.get("scaled_variance_delta", 1) < PROFILE_TOL
                or not 0 <= d.get("max_projected_score", 1) <= SCORE_LIMIT):
            raise ValueError("Incomplete or inconsistent profile solver diagnostics")
    if meta.get("boundary_ties") and status == "OK":
        notes.append("CS_BOUNDARY_TIE")
    # Default bounds in susieinf.MLE. The moments estimator does not use them.
    scale = settings["meansq"]
    for field, limits in (("sigmasq", [(.2 * scale, "SIGMA_FLOOR"), (1.2 * scale, "SIGMA_CEILING")]),
                          ("tausq", [(1.2 * scale / p, "TAU_CEILING")])):
        value = meta.get(field)
        if type(value) not in (float, int) or not math.isfinite(value) or value < 0:
            if "VARIANCE_UNAVAILABLE" not in notes:
                notes.append("VARIANCE_UNAVAILABLE")
        elif settings["method"] == "MLE":
            notes.extend(label for bound, label in limits if math.isclose(value, bound, rel_tol=1e-7))
    return notes


def read_finemapping(windows, summary, trait, observed, settings, qtls, batch=None):
    """Match every Stage 09 window to Stage 08 and the phenotype used for LD."""
    _, plan = table(windows, ["name", "QTL_ID", "chrom", "start", "end"])
    fits = json.loads(Path(summary).read_text(encoding="utf-8"))
    eligible = {r["QTL_ID"]: r for r in qtls if r["Evidence_Tier"] in TIERS[:2]}
    if (not isinstance(fits, list) or len(plan) != len(fits)
            or {w["QTL_ID"] for w in plan} != set(eligible)
            or len({w["name"] for w in plan}) != len(plan)):
        raise ValueError(f"Incomplete or duplicate SuSiE windows: {trait}")
    records = []
    null_model = None
    for w, meta in zip(plan, fits):
        region = eligible[w["QTL_ID"]]
        chrom, start, end = int(w["chrom"]), int(w["start"]), int(w["end"])
        expected = dict(window=w["name"], QTL_ID=w["QTL_ID"], chrom=chrom, start_bp=start, end_bp=end,
                        phenotype_file=f"trait.{trait}.txt", n_samples=observed, input_mode=settings["input_mode"])
        if batch:
            expected["source_batch"] = batch
        if (not w["name"] or chrom != int(region["CHR"]) or not int(region["Start"]) <= start <= end <= int(region["End"])
                or not isinstance(meta, dict) or any(meta.get(k) != v for k, v in expected.items())):
            raise ValueError(f"SuSiE window mismatch: {trait} {w['name']}")
        notes = window_notes(meta, settings)
        if settings["input_mode"] == "matched":
            ratio, rank = meta.get("null_vg_over_ve"), meta.get("n_covariates")
            if (type(ratio) not in (int, float) or not math.isfinite(ratio) or ratio < 0
                    or type(rank) is not int or not 1 <= rank < observed
                    or null_model not in (None, (ratio, rank)) or "Z_LD_MISMATCH" in notes):
                raise ValueError(f"Invalid or inconsistent matched SuSiE inputs: {trait} {w['name']}")
            null_model = ratio, rank
        records.append(dict(window=w["name"], **{k: meta[k] for k in
                            ("solver", "solver_diagnostics", "boundary_ties", "tausq_at_lower_bound") if k in meta},
                            QTL_ID=w["QTL_ID"], status=meta["status"],
                            z_ld_ratio=meta.get("z_ld_ratio"), notes=notes,
                            null_vg_over_ve=meta.get("null_vg_over_ve"), n_covariates=meta.get("n_covariates")))
    return records


def finemapping_counts(records):
    notes = [set(r["notes"]) for r in records]
    flags = sorted(set().union(*notes))
    return {
        "SuSiE_Windows": len(records),
        "SuSiE_Converged": sum(r["status"] == "OK" for r in records),
        "SuSiE_Z_LD_Warnings": sum("Z_LD_MISMATCH" in group for group in notes),
        "SuSiE_Variance_Bounds": sum(bool(group & VARIANCE_BOUNDS) for group in notes),
        "SuSiE_TauSq_LowerBound": sum(bool(r.get("tausq_at_lower_bound")) for r in records),
        "SuSiE_Notes": ",".join(flags) or ("NONE_REPORTED" if records else "NO_WINDOWS"),
    }


def prioritized_labels(qtls, genes):
    """Stage12 display labels, also checked when the finished tables are reused."""
    by_qtl = {}
    for gene in genes:
        sym = f" ({gene['Known_Symbol']})" if gene["Known_Symbol"] != "-" else ""
        by_qtl.setdefault(gene["QTL_ID"], []).append(
            f"{gene['Gene_ID']}{sym} [{gene['Evidence_Dimensions_Met']}*/PIP={gene['Max_PIP']}]")
    for row in qtls:
        yield "; ".join(by_qtl.get(row["QTL_ID"], [])) or (
            "Tier3_NotFinemapped" if row["Evidence_Tier"] == "Tier 3" else "No_Prioritized_Gene"
        )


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
