# ============================================================================
# Stage 08: Cross-Software Consensus Merging per {trait}
# Independent trait mode: no cross-trait single-env mounting
# ============================================================================


rule s08_build_qtl_consensus:
    input:
        impl = f"{SCRIPTS}/stage08/build_qtl_consensus.py",
        config_file = "config/config.yaml",
        pheno = f"{S02_OUT}/traits.clean.tsv",
        sensitivity = f"{SCRIPTS}/stage08/sensitivity.py",
        signals = f"{SCRIPTS}/stage08/local_signals.py",
        helper = f"{SCRIPTS}/stage08/trait_hit_qc.py",
        qc_json = SCAN_QC,
        var_stats = f"{S01_OUT}/03.variant_qc/variant_qc_stats.tsv",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        fit_contract = f"{PROJ}/workflow/fast3.py",
        gapit_contract = f"{PROJ}/workflow/gapit.py",
        blink_audit = f"{T_S05}/blink/blink_audit.json" if M_SW["blink"] else [],
        mlmm_audit = f"{T_S05}/mlmm/mlmm_audit.json" if M_SW["mlmm"] else [],
        fast3_audit = f"{T_S05}/fast3_qtn/fast3_qtn_audit.json" if M_SW["fast3_qtn"] else [],
        withheld = f"{T_S05}/fast3_qtn/fast3_qtn.withheld.tsv" if M_SW["fast3_qtn"] else [],
        camp_a = [f"{S04_STD}/{m}.{{trait}}.sig.tsv" for m in CAMP_A_ENABLED],
        camp_b = [f"{T_S05}/{m}/{m}.sig.tsv" for m in CAMP_B_ENABLED] if CAMP_B_ENABLED else [],
        bpea = f"{T_S06}/bpea/qtl.intervals.tsv" if USE_BPEA else [],
        qei = lambda wc: f"{OUT}/Stage06_QEI/qei_hits.tsv" if wc.trait == QEI_TARGET_TRAIT else [],
        remmax = f"{T_S06}/remmax/epiAA_standardized.tsv" if M_SW.get("remmax", True) else [],
        remmax_audit = f"{T_S06}/remmax/remmax_audit.json" if M_SW["remmax"] else [],
    output:
        hit_qc = f"{T_S08}/Candidate_Hit_QC.tsv",
        fast3 = f"{T_S08}/Fast3_Sensitivity.tsv",
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        windows = f"{T_S08}/tier12_windows.tsv",
        bed = f"{T_S08}/tier12_all.bed",
        epi_pairs = f"{T_S08}/REMMAX_QTL_Epistasis_Pairs.tsv",
        env_peaks = f"{T_S08}/Env_Specific_SingleLocus_Peaks.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage08/s08_build_qtl_consensus_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage08/s08_build_qtl_consensus_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 8
    resources:
        mem_mb = 16000,
        runtime = 90,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.master}) $(dirname {log})
        {HOST_PY} {input.impl:q} \
            --config {input.config_file} --threads {threads} \
            --pheno-tsv {input.pheno:q} --trait {wildcards.trait:q} --out-hit-qc {output.hit_qc:q} \
            --blink-audit "{input.blink_audit}" --mlmm-audit "{input.mlmm_audit}" \
            --qc-json {input.qc_json} \
            --var-stats {input.var_stats} \
            --bfile {S01_OUT}/{PRE}.final_clean \
            --camp-a-sigs {input.camp_a} \
            --camp-b-sigs {input.camp_b} \
            --fast3-audit "{input.fast3_audit}" --fast3-withheld "{input.withheld}" \
            --bpea "{input.bpea}" \
            --qei "{input.qei}" \
            --remmax "{input.remmax}" \
            --remmax-audit "{input.remmax_audit}" \
            --out-master {output.master} --out-fast3-sensitivity {output.fast3:q} \
            --out-windows {output.windows} \
            --out-bed {output.bed} \
            --out-epi-pairs {output.epi_pairs} \
            --out-env-peaks {output.env_peaks} > {log} 2>&1
        """


rule s08_interchr_review:
    input:
        impl = f"{SCRIPTS}/stage08/interchr.py",
        config_file = "config/config.yaml",
        pheno = f"{S02_OUT}/traits.clean.tsv",
        subpop = f"{S03_OUT}/admixture/sample_subpop.tsv",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        var_stats = f"{S01_OUT}/03.variant_qc/variant_qc_stats.tsv",
        gwas = f"{S04_STD}/{config['consensus']['study_wide_primary_model']}.{{trait}}.gwas.tsv",
    output:
        review = f"{T_S08}/InterChr_LD_Supplement.tsv",
        subgroups = f"{T_S08}/InterChr_LD_Subgroups.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage08/s08_interchr_review_{DOWNSTREAM_TAG}_{{trait}}.log",
    threads: 1
    resources:
        mem_mb = 3000,
        runtime = 30,
    shell:
        r"""
        {HOST_PY} {input.impl:q} --config {input.config_file:q} --trait {wildcards.trait:q} \
            --pheno-tsv {input.pheno:q} --subpop {input.subpop:q} --bfile {S01_OUT}/{PRE}.final_clean \
            --master {input.master:q} --var-stats {input.var_stats:q} --gwas {input.gwas:q} \
            --out {output.review:q} --out-subgroups {output.subgroups:q} > {log} 2>&1
        """
