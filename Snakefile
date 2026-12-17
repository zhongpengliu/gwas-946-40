# ============================================================================
# Rice 946 Multi-Trait End-to-End GWAS Pipeline (v3.5.0, Stages 00-12 and 14, publication Stage 13 via Slurm)
# Shared Stage 01-04 & DBs | Per-Trait Isolated Stage 05-12
# ============================================================================

configfile: "config/config.yaml"

include: "workflow/rules/common.smk"
include: "workflow/rules/stage01_genotype_qc.smk"
include: "workflow/rules/stage02_phenotype_model.smk"
include: "workflow/rules/stage03_structure_ld.smk"
include: "workflow/rules/stage04_single_locus_lmm.smk"
include: "workflow/rules/stage05_multilocus_gwas.smk"
include: "workflow/rules/stage06_haplotype_interaction.smk"
include: "workflow/rules/stage07_genomewide_magma.smk"
include: "workflow/rules/stage08_consensus_intervals.smk"
include: "workflow/rules/stage09_statistical_finemap.smk"
include: "workflow/rules/stage10_functional_multiomics.smk"
include: "workflow/rules/stage11_gene_haplotype_valid.smk"
include: "workflow/rules/stage12_final_delivery.smk"
include: "workflow/rules/stage14_robustness.smk"

localrules: all, target_qc, target_stage04, target_gwas, target_consensus


rule all:
    input:
        expand(f"{T_S08}/Candidate_Hit_QC.tsv", trait=GWAS_TRAITS),
        f"{S04_OUT}/gwas_lambda_qc.tsv",
        f"{S04_OUT}/AllTraits_CampA_Overview.tsv",
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_manhattan.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_qq.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        f"{OUT}/ALL40_Master_QTL_Summary.{DOWNSTREAM_TAG}.tsv",
        f"{OUT}/ALL40_Pipeline_Summary.{DOWNSTREAM_TAG}.tsv",
        f"{OUT}/ALL40_Tier_Robustness.{DOWNSTREAM_TAG}.tsv",


rule target_qc:
    input:
        f"{S01_OUT}/qc_metrics.json",
        f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        f"{S01_OUT}/{PRE}.ldprune_30k.bim",
        f"{S02_OUT}/traits.clean.tsv",
        f"{S02_OUT}/phenotype_audit.json",
        f"{S03_OUT}/covariates/pca_covariates.tsv",
        f"{S03_OUT}/admixture/sample_subpop.tsv",
        f"{S03_OUT}/ld_decay/ld_decay.summary.tsv",
        f"{S03_OUT}/ldblock/global_ldblock.done",


rule target_stage04:
    input:
        f"{S04_OUT}/gwas_lambda_qc.tsv",
        f"{S04_OUT}/AllTraits_CampA_Overview.tsv",
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_manhattan.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_qq.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),


rule target_gwas:
    input:
        f"{S04_OUT}/gwas_lambda_qc.tsv",
        f"{S04_OUT}/AllTraits_CampA_Overview.tsv",
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_manhattan.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_qq.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        expand(f"{OUT}/traits/{{trait}}/Stage05_MultiLocus_GWAS/{{m}}/done", trait=GWAS_TRAITS, m=CAMP_B_ENABLED) if CAMP_B_ENABLED else [],
        expand(f"{OUT}/traits/{{trait}}/Stage06_Haplotype_Interaction/bpea/qtl.intervals.tsv", trait=GWAS_TRAITS) if USE_BPEA else [],
        expand(f"{OUT}/traits/{{trait}}/Stage06_Haplotype_Interaction/remmax/epiAA_standardized.tsv", trait=GWAS_TRAITS) if M_SW.get("remmax", True) else [],
        expand(f"{OUT}/traits/{{trait}}/Stage07_MAGMA/magma.{{trait}}.genes.fdr.tsv", trait=GWAS_TRAITS) if M_SW.get("magma", True) else [],


rule target_consensus:
    input:
        expand(f"{T_S08}/Candidate_Hit_QC.tsv", trait=GWAS_TRAITS),
        expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage08_Consensus/Master_QTL_Consensus.tsv", trait=GWAS_TRAITS),
        expand(f"{OUT}/traits/{{trait}}/{DOWNSTREAM_TAG}/Stage08_Consensus/tier12_windows.tsv", trait=GWAS_TRAITS),
