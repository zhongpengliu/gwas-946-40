"""One model contract for batch creation and the step-by-step workflow."""

SINGLE_LOCUS = ("rmvp_mlm", "gemma_lmm", "emmax", "emmax_cov")
MULTI_LOCUS = ("rmvp_farmcpu", "fast3_qtn", "blink", "blupmrllm")
REQUIRED = {"gemma_lmm", "rmvp_mlm", "magma", "susie_inf", "snpeff", "ricepilaf"}
SUPPORTED = REQUIRED.union(SINGLE_LOCUS, MULTI_LOCUS,
                           {"bpea", "remmax", "fast3_qei", "conditional_lmm", "ldblockshow"})


def validate_models(cfg):
    switches = cfg["models"]
    unknown = switches.keys() - SUPPORTED
    if unknown:
        raise ValueError(f"Unknown model switches: {sorted(unknown)}")
    for key in SUPPORTED:
        if not isinstance(switches.get(key), bool):
            raise ValueError(f"models.{key} must be true or false")
    if switches["fast3_qei"]:
        raise ValueError("Independent quantitative traits only. Disable fast3_qei.")
    if switches["emmax"] != switches["emmax_cov"]:
        raise ValueError("emmax and emmax_cov share a rule. Enable or disable them together.")
    disabled = sorted(key for key in REQUIRED if not switches[key])
    if disabled:
        raise ValueError(f"Required for complete-case tests and four-dimensional evidence: {disabled}")
    fine = cfg["finemapping"]
    if fine.get("enable_conditional_lmm", switches["conditional_lmm"]) != switches["conditional_lmm"]:
        raise ValueError("Conflicting conditional settings. Use models.conditional_lmm only.")
    for key, model in [("susie_source_model", fine.get("susie_source_model", "gemma_lmm")),
                       ("study_wide_primary_model", cfg["consensus"].get("study_wide_primary_model", "gemma_lmm"))]:
        if model not in SINGLE_LOCUS or not switches[model]:
            raise ValueError(f"{key} must name an enabled single-locus model: {model}")
