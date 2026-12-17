# ============================================================================
# Stage 08: Cross-Software Consensus Merging per {trait}
# Independent trait mode: no cross-trait single-env mounting
# ============================================================================


rule s08_build_qtl_consensus:
    input:
        impl = f"{SCRIPTS}/stage08/build_qtl_consensus.py",
        config_file = "config/config.yaml",
        pheno = f"{S02_OUT}/traits.clean.tsv",
        helper = f"{SCRIPTS}/stage08/trait_hit_qc.py",
        qc_json = f"{S01_OUT}/qc_metrics.json",
        var_stats = f"{S01_OUT}/03.variant_qc/variant_qc_stats.tsv",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        camp_a = [f"{S04_STD}/{m}.{{trait}}.sig.tsv" for m in CAMP_A_ENABLED],
        camp_b = [f"{T_S05}/{m}/{m}.sig.tsv" for m in CAMP_B_ENABLED] if CAMP_B_ENABLED else [],
        bpea = f"{T_S06}/bpea/qtl.intervals.tsv" if USE_BPEA else [],
        qei = lambda wc: f"{OUT}/Stage06_QEI/qei_hits.tsv" if wc.trait == QEI_TARGET_TRAIT else [],
        remmax = f"{T_S06}/remmax/epiAA_standardized.tsv" if M_SW.get("remmax", True) else [],
    output:
        hit_qc = f"{T_S08}/Candidate_Hit_QC.tsv",
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        windows = f"{T_S08}/tier12_windows.tsv",
        bed = f"{T_S08}/tier12_all.bed",
        epi_pairs = f"{T_S08}/REMMAX_QTL_Epistasis_Pairs.tsv",
        env_peaks = f"{T_S08}/Env_Specific_SingleLocus_Peaks.tsv",
    params:
        settings = json.dumps({k: config[k] for k in ("consensus", "fast3", "blupmrllm", "traits", "finemapping", "runtime")}, sort_keys=True),
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage08/s08_build_qtl_consensus_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage08/s08_build_qtl_consensus_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 4
    resources:
        mem_mb = 16000,
        runtime = 90,
        cpus_per_task = 4,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.master}) $(dirname {log})
        {HOST_PY} {input.impl:q} \
            --config {input.config_file} --settings {params.settings:q} \
            --pheno-tsv {input.pheno:q} --trait {wildcards.trait:q} --out-hit-qc {output.hit_qc:q} \
            --qc-json {input.qc_json} \
            --var-stats {input.var_stats} \
            --bfile {S01_OUT}/{PRE}.final_clean \
            --camp-a-sigs {input.camp_a} \
            --camp-b-sigs {input.camp_b} \
            --bpea "{input.bpea}" \
            --qei "{input.qei}" \
            --remmax "{input.remmax}" \
            --out-master {output.master} \
            --out-windows {output.windows} \
            --out-bed {output.bed} \
            --out-epi-pairs {output.epi_pairs} \
            --out-env-peaks {output.env_peaks} > {log} 2>&1
        """
