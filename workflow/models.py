"""One model contract for batch creation and the step-by-step workflow."""
import json
import math
import re
from pathlib import Path

VERSION = "4.9.1"
V49_SOURCES = ("4.9.0", VERSION)
V48_SOURCES = ("4.8.0", "4.8.1", *V49_SOURCES)
REVIEW_SOURCES = ("4.7.0", *V48_SOURCES)
SIGNAL_SOURCES = ("4.6.0-rc.2", *REVIEW_SOURCES)
V46_SOURCES = ("4.6.0", *SIGNAL_SOURCES)
Z_LD_LIMIT = 1.0 + 1e-8  # numerical tolerance on the matched inner-product bound
# MAGMA v1.10 requires this many observed samples for --pval N= in either mode.
MAGMA_MIN_N = 50
SINGLE_LOCUS = ("rmvp_mlm", "gemma_lmm", "emmax", "emmax_cov")
MULTI_LOCUS = ("rmvp_farmcpu", "fast3_qtn", "blink", "mlmm", "blupmrllm")
REQUIRED = {"gemma_lmm", "rmvp_mlm", "magma", "susie_inf", "snpeff"}
SUPPORTED = REQUIRED.union(SINGLE_LOCUS, MULTI_LOCUS,
                           {"ricepilaf", "bpea", "remmax", "fast3_qei", "conditional_lmm", "ldblockshow"})


def scan_qc_path(cfg):
    """Keep an external panel immutable, including its original QC metrics."""
    out = Path(cfg["output_dir"])
    if "panel_dir" in cfg:
        models = cfg["models"]
        if cfg.get("pipeline_version", VERSION) in V48_SOURCES and (models["blink"] or models["mlmm"]):
            return out / "Stage05_GAPIT_Panel/qc_metrics.json"
        out = Path(cfg["panel_dir"])
    return out / "Stage01_GenotypeQC/qc_metrics.json"


def analysis_tag(cfg):
    bpea = cfg["models"]["bpea"]
    tag = str(cfg.get("downstream_tag", "auto")).strip()
    if tag in ("", "auto"):
        return "with_bpea" if bpea else "no_bpea"
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", tag):
        raise ValueError("Invalid downstream_tag")
    wrong_mode = "no_bpea" if bpea else "with_bpea"
    if re.search(rf"(^|[_.-]){wrong_mode}($|[_.-])", tag, re.I):
        raise ValueError("downstream_tag conflicts with use_bpea")
    return tag


def remmax_fit(path):
    """Read the fit decision even for a header-only interaction table."""
    if not path:
        return "DISABLED", 0
    audit = json.loads(Path(path).read_text(encoding="utf-8"))
    fit = audit.get("variance_fit")
    n = audit.get("n_exact_lt_pcut_pairs", audit.get("n_prefiltered_pairs"))
    if (audit.get("model") != "remmax_aa" or fit not in ("CONVERGED", "NOT_CONVERGED", "UNVERIFIED")
            or type(n) is not int or n < 0):
        raise ValueError(f"Invalid REMMAX fit audit: {path}")
    return fit, n


def remmax_hub_warning(bh_hits, share):
    """The same cutoffs apply when reporting and checking the Stage06 decision."""
    return bh_hits >= 20 and share >= 0.20


def hub_diagnostics(manifest):
    """Never infer a negative decision from absent or unusable interaction evidence."""
    warning = manifest.get("remmax_hub_warning")
    share = manifest.get("remmax_top_hub_share")
    fit = manifest.get("remmax_variance_fit")
    marker = manifest.get("remmax_top_hub_snp")
    hits = manifest.get("remmax_sig_bh_fdr")
    current = manifest.get("pipeline_version") == VERSION
    if not current and (warning is None or share is None):
        status = "NOT_RECORDED"
    elif fit != "CONVERGED":
        if current and (fit not in ("DISABLED", "NOT_CONVERGED", "UNVERIFIED")
                        or warning or marker or share or hits):
            raise ValueError("REMMAX hub evidence conflicts with the model fit")
        status = "DISABLED" if fit == "DISABLED" else "NOT_ESTIMABLE"
    else:
        if type(warning) is not bool or type(share) not in (int, float) or not 0 <= share <= 1:
            raise ValueError("Malformed REMMAX hub diagnostics")
        if current:
            if type(hits) is not int or hits < 0 or "remmax_top_hub_snp" not in manifest:
                raise ValueError("Incomplete REMMAX hub diagnostics")
            reported = manifest.get("remmax_reported_pairs")
            if type(reported) is not int or hits > reported or warning != remmax_hub_warning(hits, share):
                raise ValueError("Inconsistent REMMAX hit count or hub warning")
            if hits:
                # Stage06 rounds the fraction to four places. At least one pair must contain the marker.
                pairs = max(1, round(hits * share))
                if not isinstance(marker, str) or not marker.strip() or round(pairs / hits, 4) != share:
                    raise ValueError("Inconsistent REMMAX hub marker or share")
            elif share or marker is not None:
                raise ValueError("REMMAX hub recorded without any BH hits")
        return dict(REMMAX_Hub_Warn="Yes" if warning else "No",
                    REMMAX_Top_Hub=marker or "NA",
                    REMMAX_Top_Hub_Share=share)
    return dict(REMMAX_Hub_Warn=status, REMMAX_Top_Hub="NA", REMMAX_Top_Hub_Share="NA")


def remmax_audit_summary(path):
    """Return REMMAX fit, screening counts, and hub-SNP inflation diagnostics."""
    if not path:
        return {
            "variance_fit": "DISABLED",
            "n_approx_screened_pairs": None,
            "n_exact_lt_pcut_pairs": 0,
            "n_sig_bonf": None,
            "n_sig_bh_fdr": None,
            "top_hub_snp": None,
            "top_hub_snp_pairs": 0,
            "top_hub_snp_share": 0.0,
            "hub_inflation_warning": False,
        }
    fit, n_exact = remmax_fit(path)
    audit = json.loads(Path(path).read_text(encoding="utf-8"))
    return {
        "variance_fit": fit,
        "n_approx_screened_pairs": audit.get("n_approx_screened_pairs"),
        "n_exact_lt_pcut_pairs": n_exact,
        "n_sig_bonf": audit.get("n_sig_bonf"),
        "n_sig_bh_fdr": audit.get("n_sig_bh_fdr"),
        "top_hub_snp": audit.get("top_hub_snp"),
        "top_hub_snp_pairs": audit.get("top_hub_snp_pairs", 0),
        "top_hub_snp_share": audit.get("top_hub_snp_share"),
        "hub_inflation_warning": audit.get("hub_inflation_warning"),
    }


def validate_models(cfg):
    switches = cfg["models"]
    unknown = switches.keys() - SUPPORTED
    if unknown:
        raise ValueError(f"Unknown model switches: {sorted(unknown)}")
    current = cfg.get("pipeline_version", VERSION) in V48_SOURCES
    for key in SUPPORTED if current else SUPPORTED - {"mlmm"}:
        if not isinstance(switches.get(key), bool):
            raise ValueError(f"models.{key} must be true or false")
    if current and (switches["blink"] or switches["mlmm"]):
        qc = cfg["qc"]
        w, step, r2 = (qc.get("panel_hd_ld_" + k) for k in ("window", "step", "r2"))
        if (type(w) is not int or type(step) is not int or not 1 <= step <= w
                or type(r2) not in (int, float) or not 0 < r2 < 1):
            raise ValueError("Expected panel_hd LD settings with 1 <= step <= window and 0 < r2 < 1")
    if switches["fast3_qei"]:
        raise ValueError("Independent quantitative traits only. Disable fast3_qei.")
    if switches["emmax"] != switches["emmax_cov"]:
        raise ValueError("emmax and emmax_cov use the same genotype preparation. Enable or disable them together.")
    disabled = sorted(key for key in REQUIRED if not switches[key])
    if disabled:
        raise ValueError(f"Required for complete-case tests and four-dimensional evidence: {disabled}")
    fine = cfg["finemapping"]
    consensus = cfg["consensus"]
    magma = cfg.setdefault("magma", {})
    if not isinstance(magma, dict):
        raise ValueError("Expected magma.source_model")
    cfg.setdefault("random_seed", 2026)
    if type(cfg["random_seed"]) is not int or not 0 <= cfg["random_seed"] <= 2147483647:
        raise ValueError("random_seed must be a non-negative R integer")
    fine.setdefault("susie_source_model", "gemma_lmm")
    if fine.setdefault("input_mode", "matched") not in ("matched", "wald"):
        raise ValueError("finemapping.input_mode must be matched or wald")
    if fine["input_mode"] == "matched" and fine["susie_source_model"] != "gemma_lmm":
        raise ValueError("Matched fine mapping requires gemma_lmm. For other source models select --finemap-mode wald.")
    legacy = cfg.get("pipeline_version", VERSION) in ("4.4.0", "4.5.0")
    # Reading an older delivery must preserve its effective configuration for the Stage12 check.
    if not legacy:
        fine.setdefault("solver", "original" if fine.get("method") == "moments" else "profile")
    if fine.get("solver", "original") not in ("profile", "original"):
        raise ValueError("finemapping.solver must be profile or original")
    if fine.get("solver") == "profile" and fine.get("method", "MLE") == "moments":
        raise ValueError("Use --finemap-solver original with the moments estimator")
    if switches["fast3_qtn"] and isinstance(cfg.get("fast3"), dict):
        if not legacy:
            cfg["fast3"].setdefault("calibration", "full")
        if cfg["fast3"].get("calibration", "original") not in ("full", "original"):
            raise ValueError("fast3.calibration must be full or original")
    fine.setdefault("coverage", .95)
    gemma = cfg.setdefault("gemma", {})
    if not isinstance(gemma, dict) or gemma.setdefault("mode", "chromosome") not in ("chromosome", "serial"):
        raise ValueError("gemma.mode must be chromosome or serial")
    magma.setdefault("source_model", "gemma_lmm")
    if magma.setdefault("mode", "chromosome") not in ("chromosome", "serial"):
        raise ValueError("magma.mode must be chromosome or serial")
    consensus.setdefault("study_wide_primary_model", "gemma_lmm")
    consensus.setdefault("tier1_min_lead_r2", .6)
    if type(fine["coverage"]) not in (int, float) or not 0 < fine["coverage"] < 1:
        raise ValueError("finemapping.coverage must be between zero and one")
    scale = fine.setdefault("meansq", 1.0)
    if type(scale) not in (int, float) or not math.isfinite(scale) or scale <= 0:
        raise ValueError("finemapping.meansq must be positive and finite")
    if fine.setdefault("method", "MLE") not in ("MLE", "moments"):
        raise ValueError("finemapping.method must be MLE or moments")
    r2 = consensus["tier1_min_lead_r2"]
    if type(r2) not in (int, float) or not 0 < r2 <= 1:
        raise ValueError("Invalid tier1_min_lead_r2")
    if fine.get("enable_conditional_lmm", switches["conditional_lmm"]) != switches["conditional_lmm"]:
        raise ValueError("Conflicting conditional settings. Use models.conditional_lmm only.")
    for key, model in [("susie_source_model", fine["susie_source_model"]),
                       ("magma.source_model", magma["source_model"]),
                       ("study_wide_primary_model", consensus["study_wide_primary_model"])]:
        if model not in SINGLE_LOCUS or not switches[model]:
            raise ValueError(f"{key} must name an enabled single-locus model: {model}")
