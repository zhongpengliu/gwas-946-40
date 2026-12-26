# ============================================================================
# Stage 11: Strand-Aware 3D/4D Unweighted Gene Prioritization &
#           Candidate Gene CDS + Untyped Haplotype Stratification Validation per {trait}
# ============================================================================


rule s11_gene_prioritization:
    input:
        impl = f"{SCRIPTS}/stage11/gene_triangulation.py",
        config_file = "config/config.yaml",
        windows = f"{T_S08}/tier12_windows.tsv",
        gff3 = config["input"]["ref_gff3"],
        susie_summary = f"{T_S09}/susie_inf/susie_summary.json",
        susie_pips = f"{T_S09}/susie_inf/susie_all_pips.tsv",
        magma_fdr = f"{T_S07}/magma.{{trait}}.genes.fdr.tsv",
        ann_vcf = f"{T_S10}/snpeff/tier12_all.ann.vcf",
        gwas_mlm = f"{S04_STD}/rmvp_mlm.{{trait}}.gwas.tsv",
        rp_top = f"{T_S10}/ricepilaf/ricepilaf_top_genes.tsv" if M_SW.get("ricepilaf", True) else [],
        rp_qc = f"{T_S10}/ricepilaf/ricepilaf_window_qc.tsv" if M_SW.get("ricepilaf", True) else [],
        rp_done = f"{T_S10}/ricepilaf/ricepilaf.done" if M_SW.get("ricepilaf", True) else [],
    params:
        rp_opt = f"--ricepilaf-dir {T_S10}/ricepilaf" if M_SW.get("ricepilaf", True) else "",
    output:
        all_genes = f"{T_S11}/Master_Gene_Prioritization_All.tsv",
        top_genes = f"{T_S11}/Top_Candidate_Genes_Per_QTL.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage11/s11_gene_prioritization_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage11/s11_gene_prioritization_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 5
    resources:
        mem_mb = 16000,
        runtime = 90,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.all_genes}) $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --workers {threads} \
            --config {input.config_file} --trait {wildcards.trait:q} --windows-tsv {input.windows} --gff3 {input.gff3} \
            --susie-pips {input.susie_pips} --magma-fdr {input.magma_fdr} \
            --ann-vcf {input.ann_vcf} --gwas-mlm {input.gwas_mlm} \
            {params.rp_opt} \
            --out-all {output.all_genes} --out-top {output.top_genes} > {log} 2>&1
        """


# The sample QC table from Stage 01 precedes final marker filtering.
# Measure genome-wide call rates on the actual panel once per batch.
rule s11_panel_call_rates:
    input:
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        rates = f"{OUT}/Stage11_Coverage/Panel_Call_Rates.imiss",
        sites = temp(f"{OUT}/Stage11_Coverage/Panel_Call_Rates.lmiss"),
    log:
        f"{LOG_DIR}/stage11/s11_panel_call_rates.log",
    threads: 4
    resources:
        mem_mb = 4000,
        runtime = 30,
    shell:
        r"""
        mkdir -p {OUT}/Stage11_Coverage $(dirname {log})
        {HOST_PLINK} --bfile {S01_OUT}/{PRE}.final_clean --allow-extra-chr --missing \
            --threads {threads} --out {OUT}/Stage11_Coverage/Panel_Call_Rates > {log} 2>&1
        """


rule s11_haplotype_validation:
    input:
        impl = f"{SCRIPTS}/stage11/validate_gene_haplotypes.py",
        config_file = "config/config.yaml",
        top_genes = f"{T_S11}/Top_Candidate_Genes_Per_QTL.tsv",
        pair_impl = f"{SCRIPTS}/stage11/compare_candidates.py",
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        raw_tbi = f"{S01_OUT}/{PRE}.keep.vcf.gz.tbi",
        review_impl = f"{SCRIPTS}/stage11/missingness.py",
        rates = f"{OUT}/Stage11_Coverage/Panel_Call_Rates.imiss",
        depth_helper = f"{SCRIPTS}/vcf_depth.py",
        raw_vcf = f"{S01_OUT}/{PRE}.keep.vcf.gz",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        phe = f"{S02_OUT}/traits.clean.tsv",
        subpop = f"{S03_OUT}/admixture/sample_subpop.tsv",
        q_uni = f"{S03_OUT}/covariates/pca_covariates.tsv",
        kin = f"{S03_OUT}/kinship/kinship.sXX.txt",
    output:
        strat = f"{T_S11}/Top_Gene_Haplotypes_Stratified.tsv",
        pairs = f"{T_S11}/Candidate_Pairs.tsv",
        review = f"{T_S11}/Haplotype_Missingness_Audit.tsv",
        depths = f"{T_S11}/Haplotype_Depth_Diagnostics.tsv",
        contrasts = f"{T_S11}/Top_Gene_Haplotype_Contrasts.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage11/s11_haplotype_validation_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage11/s11_haplotype_validation_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 8
    resources:
        mem_mb = 16000,
        runtime = 90,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.strat}) $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --workers {threads} \
            --config {input.config_file} --top-genes {input.top_genes} \
            --raw-vcf {input.raw_vcf} --clean-fam {input.fam} --pheno-tsv {input.phe} \
            --subpop-tsv {input.subpop} --q-uni {input.q_uni} --kin {input.kin} \
            --primary-trait {wildcards.trait} \
            --sif {SIF} --bind {BIND} --container {CONTAINER} \
            --master-qtl {input.master:q} --out-pairs {output.pairs:q} \
            --call-rates {input.rates:q} --out-review {output.review:q} --out-depths {output.depths:q} \
            --out-strat {output.strat} --out-contrasts {output.contrasts} > {log} 2>&1
        """
