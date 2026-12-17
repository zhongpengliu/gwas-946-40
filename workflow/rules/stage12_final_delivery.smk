# ============================================================================
# Stage 12: Per-{trait} Final Delivery + All-trait Cross-Trait Summary
# ============================================================================

import hashlib
import json

# The controller attaches an immutable Stage 00 snapshot. Direct runs do not
# inherit a previous controller's environment. Ignore its path in the run hash.
ENV_VER_OPT = config.get("env_versions_file")
S12_EFFECTIVE_CONFIG = dict(config, downstream_tag=DOWNSTREAM_TAG, use_bpea=USE_BPEA)
S12_EFFECTIVE_CONFIG.pop("env_versions_file", None)
S12_EFFECTIVE_CONFIG.pop("step", None)
S12_CONFIG_SHA = hashlib.sha256(
    json.dumps(S12_EFFECTIVE_CONFIG, sort_keys=True, separators=(",", ":")).encode()
).hexdigest()


rule s12_backfill_and_manifest:
    input:
        impl = f"{SCRIPTS}/stage12/finalize_master_and_manifest.py",
        config_file = "config/config.yaml",
        env_json = [ENV_VER_OPT] if ENV_VER_OPT else [],
        master_qtl = f"{T_S08}/Master_QTL_Consensus.tsv",
        top_genes = f"{T_S11}/Top_Candidate_Genes_Per_QTL.tsv",
        strat_haps = f"{T_S11}/Top_Gene_Haplotypes_Stratified.tsv",
        qc_json = f"{S01_OUT}/qc_metrics.json",
        pheno_json = f"{S02_OUT}/phenotype_audit.json",
        remmax_audit = f"{T_S06}/remmax/remmax_audit.json" if M_SW["remmax"] else [],
        fast3_audit = f"{T_S05}/fast3_qtn/fast3_qtn_audit.json" if M_SW["fast3_qtn"] else [],
        blup_audit = f"{T_S05}/blupmrllm/blupmrllm_audit.json" if M_SW["blupmrllm"] else [],
        lambda_qc = f"{S04_OUT}/gwas_lambda_qc.tsv",
        ld_decay = f"{S03_OUT}/ld_decay/ld_decay.summary.tsv",
        global_blk = f"{S03_OUT}/ldblock/global_ldblock.done" if M_SW.get("ldblockshow", True) else [],
    output:
        master = f"{T_S12}/Master_QTL_Consensus_with_Genes.tsv",
        top_genes = f"{T_S12}/Top_Candidate_Genes_Per_QTL.tsv",
        strat_haps = f"{T_S12}/Top_Gene_Haplotypes_Stratified.tsv",
        manifest = f"{T_S12}/run_manifest.json",
    params:
        downstream_tag = DOWNSTREAM_TAG,
        use_bpea = str(USE_BPEA).lower(),
        effective_sha = S12_CONFIG_SHA,
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage12/s12_backfill_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage12/s12_backfill_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.master}) $(dirname {log})
        {HOST_PY} {SCRIPTS}/stage12/finalize_master_and_manifest.py \
            --config {input.config_file} --master-qtl {input.master_qtl} \
            --top-genes {input.top_genes} --strat-haps {input.strat_haps} \
            --qc-json {input.qc_json} --pheno-json {input.pheno_json} \
            --remmax-audit "{input.remmax_audit}" --fast3-audit "{input.fast3_audit}" \
            --blup-audit "{input.blup_audit}" \
            --lambda-qc {input.lambda_qc} --env-json {input.env_json:q} \
            --trait {wildcards.trait:q} --downstream-tag {params.downstream_tag:q} \
            --use-bpea {params.use_bpea} --effective-config-sha256 {params.effective_sha} \
            --out-master {output.master} --out-top {output.top_genes} \
            --out-strat {output.strat_haps} --out-manifest {output.manifest} > {log} 2>&1
        """


rule s12_plot_figures:
    input:
        impl = f"{SCRIPTS}/stage12/plot_publication_figures.R",
        master = f"{T_S12}/Master_QTL_Consensus_with_Genes.tsv",
        top_genes = f"{T_S12}/Top_Candidate_Genes_Per_QTL.tsv",
        pips = f"{T_S09}/susie_inf/susie_all_pips.tsv",
        strat_haps = f"{T_S12}/Top_Gene_Haplotypes_Stratified.tsv",
    output:
        fig1_png = f"{T_S12}/Fig1_Multimodel_Consensus.png",
        fig1_pdf = f"{T_S12}/Fig1_Multimodel_Consensus.pdf",
        fig2_png = f"{T_S12}/Fig2_FineMapping_Gene_Triangulation.png",
        fig2_pdf = f"{T_S12}/Fig2_FineMapping_Gene_Triangulation.pdf",
        fig3_png = f"{T_S12}/Fig3_Candidate_Haplotype_Effects.png",
        fig3_pdf = f"{T_S12}/Fig3_Candidate_Haplotype_Effects.pdf",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage12/s12_plot_figures_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage12/s12_plot_figures_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 2
    resources:
        mem_mb = 12000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.fig1_png}) $(dirname {log})
        {SING} Rscript {SCRIPTS}/stage12/plot_publication_figures.R \
            --qtl {input.master} --top-genes {input.top_genes} \
            --susie-pips {input.pips} --hap-strat {input.strat_haps} \
            --trait {wildcards.trait} \
            --out-dir $(dirname {output.fig1_png}) > {log} 2>&1
        """


rule s12_write_report:
    input:
        impl = f"{SCRIPTS}/stage12/write_final_report.py",
        manifest = f"{T_S12}/run_manifest.json",
        master = f"{T_S12}/Master_QTL_Consensus_with_Genes.tsv",
        top_genes = f"{T_S12}/Top_Candidate_Genes_Per_QTL.tsv",
        complete_case = f"{T_S09}/audit/complete_case_sensitivity.tsv",
        depth_audit = f"{T_S09}/audit/lead_raw_depth_audit.tsv",
        cond_lmm = f"{T_S09}/conditional/conditional_lmm_summary.tsv" if M_SW.get("conditional_lmm", True) else [],
        hap_contrasts = f"{T_S11}/Top_Gene_Haplotype_Contrasts.tsv",
        ldblock_man = f"{T_S09}/ldblock/ldblock_manifest.tsv" if M_SW.get("ldblockshow", True) else [],
    params:
        cond_opt = "--cond-lmm" if M_SW.get("conditional_lmm", True) else "",
    output:
        report = f"{T_S12}/Final_Integrated_GWAS_Report.md",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage12/s12_write_report_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage12/s12_write_report_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.report}) $(dirname {log})
        {HOST_PY} {SCRIPTS}/stage12/write_final_report.py \
            --manifest {input.manifest} --master-qtl {input.master} \
            --top-genes {input.top_genes} --depth-audit {input.depth_audit} --complete-case {input.complete_case} \
            {params.cond_opt} {input.cond_lmm:q} --hap-contrasts {input.hap_contrasts} \
            --trait {wildcards.trait} \
            --out-md {output.report} > {log} 2>&1
        """


rule s12_all_traits_summary:
    input:
        impl = f"{SCRIPTS}/stage12/aggregate_all_traits.py",
        manifests = expand(f"{T_S12}/run_manifest.json", trait=GWAS_TRAITS),
        masters = expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage12_Final_Delivery/Master_QTL_Consensus_with_Genes.tsv", trait=GWAS_TRAITS),
        top_genes = expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage12_Final_Delivery/Top_Candidate_Genes_Per_QTL.tsv", trait=GWAS_TRAITS),
        reports = expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage12_Final_Delivery/Final_Integrated_GWAS_Report.md", trait=GWAS_TRAITS),
        figs = expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage12_Final_Delivery/Fig{{fig}}.{{ext}}", trait=GWAS_TRAITS, fig=["1_Multimodel_Consensus", "2_FineMapping_Gene_Triangulation", "3_Candidate_Haplotype_Effects"], ext=["png", "pdf"]),
        lambda_qc = f"{S04_OUT}/gwas_lambda_qc.tsv",
    output:
        qtl_summary = f"{OUT}/{SUMMARY}_Master_QTL_Summary.{DOWNSTREAM_TAG}.tsv",
        ld_crosstab = f"{OUT}/{SUMMARY}_Tier_x_LD_CrossTab.{DOWNSTREAM_TAG}.tsv",
        pipe_summary = f"{OUT}/{SUMMARY}_Pipeline_Summary.{DOWNSTREAM_TAG}.tsv",
    params:
        traits_csv = ",".join(GWAS_TRAITS),
        traits_dir = f"{OUT}/traits",
    log:
        f"{LOG_DIR}/stage12/s12_all_traits_summary_{DOWNSTREAM_TAG}.log",
    benchmark:
        f"{BENCH_DIR}/stage12/s12_all_traits_summary_{DOWNSTREAM_TAG}.tsv",
    threads: 1
    resources:
        mem_mb = 8000,
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {HOST_PY} {SCRIPTS}/stage12/aggregate_all_traits.py \
            --traits-dir {params.traits_dir} \
            --traits-csv "{params.traits_csv}" \
            --downstream-tag "{DOWNSTREAM_TAG}" \
            --out-qtl {output.qtl_summary} \
            --out-summary {output.pipe_summary} > {log} 2>&1
        """
