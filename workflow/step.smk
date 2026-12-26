# Load only the selected stage. Missing upstream files cannot schedule other stages.
configfile: "config/config.yaml"
import sys
sys.path.insert(0, config["project_dir"])
from workflow.models import validate_models
validate_models(config)
include: "rules/common.smk"

STEP = config["step"]
if STEP in ("s01", "s03") and "panel_dir" in config:
    raise ValueError("Read-only external panel")

if STEP == "s01":
    include: "rules/stage01_genotype_qc.smk"
    if USE_HD:
        include: "rules/hd_panel.smk"
    targets = [SCAN_QC, f"{S01_OUT}/{PRE}.keep.vcf.gz.tbi"]

elif STEP == "s02":
    include: "rules/stage02_phenotype_model.smk"
    targets = [f"{S02_OUT}/phenotype_audit.json"]

elif STEP == "s03":
    include: "rules/stage03_structure_ld.smk"
    targets = [f"{S03_OUT}/covariates/pca_covariates.tsv", f"{S03_OUT}/kinship/kinship.ids.tsv",
               f"{S03_OUT}/covariates/pca.pc1_pc2.pdf", f"{S03_OUT}/admixture/sample_subpop.tsv",
               f"{S03_OUT}/ld_decay/ld_decay.summary.tsv"]
    if M_SW["ldblockshow"]:
        targets.append(f"{S03_OUT}/ldblock/global_ldblock.done")

elif STEP == "s04":
    include: "rules/stage04_single_locus_lmm.smk"
    targets = [f"{S04_OUT}/gwas_lambda_qc.tsv"]
    targets += expand(f"{S04_OUT}/figures/{{model}}.{{trait}}_qq.png", model=CAMP_A_ENABLED, trait=GWAS_TRAITS)

elif STEP == "s05":
    if USE_HD and "panel_dir" in config:
        include: "rules/hd_panel.smk"
    include: "rules/stage05_multilocus_gwas.smk"
    targets = expand(f"{T_S05}/{{model}}/done", trait=GWAS_TRAITS, model=CAMP_B_ENABLED)

elif STEP == "s06":
    include: "rules/stage06_haplotype_interaction.smk"
    targets = []
    if USE_BPEA:
        targets += expand(f"{T_S06}/bpea/qtl.intervals.tsv", trait=GWAS_TRAITS)
    if M_SW.get("remmax", True):
        targets += expand(f"{T_S06}/remmax/epiAA_standardized.tsv", trait=GWAS_TRAITS)

elif STEP == "s07":
    include: "rules/stage07_genomewide_magma.smk"
    targets = expand(f"{T_S07}/magma.{{trait}}.genes.fdr.tsv", trait=GWAS_TRAITS)

elif STEP == "s08":
    include: "rules/stage08_consensus_intervals.smk"
    targets = expand(f"{T_S08}/{{product}}", trait=GWAS_TRAITS,
                     product=["Master_QTL_Consensus.tsv","InterChr_LD_Supplement.tsv"])

elif STEP == "s09":
    include: "rules/stage09_statistical_finemap.smk"
    products = ["susie_inf/susie_summary.json", "audit/complete_case_sensitivity.tsv"]
    if M_SW["ldblockshow"]:
        products.append("ldblock/ldblock_manifest.tsv")
    if M_SW["conditional_lmm"]:
        products.extend(["conditional/conditional_lmm_summary.tsv", "conditional/split_signal_conditional.tsv"])
    targets = expand(f"{T_S09}/{{product}}", trait=GWAS_TRAITS, product=products)

elif STEP == "s10":
    include: "rules/stage10_functional_multiomics.smk"
    s10_products = ["snpeff/tier12_all.ann.vcf"] + (["ricepilaf/ricepilaf.done"] if M_SW["ricepilaf"] else [])
    targets = expand(f"{T_S10}/{{product}}", trait=GWAS_TRAITS, product=s10_products)
    targets += expand(f"{S10_SNPEFF_DB}/panel/Chr{{number}}.ann.vcf.gz.tbi", number=list(PANEL_CHROM))

elif STEP == "s11":
    include: "rules/stage11_gene_haplotype_valid.smk"
    targets = expand(f"{T_S11}/Top_Gene_Haplotype_Contrasts.tsv", trait=GWAS_TRAITS)

elif STEP == "s12":
    include: "rules/stage12_final_delivery.smk"
    targets = [f"{OUT}/{SUMMARY}_Pipeline_Summary.{DOWNSTREAM_TAG}.tsv"]

elif STEP == "s13":
    include: "rules/stage13_candidates.smk"
    targets = [f"{OUT}/Stage13_Candidates/Candidates.tsv", f"{OUT}/Stage13_Candidates/Trait_Coverage.tsv"]

elif STEP == "s14":
    include: "rules/stage14_robustness.smk"
    targets = [f"{OUT}/{SUMMARY}_Tier_Robustness.{DOWNSTREAM_TAG}.tsv"]

else:
    raise ValueError(f"Unknown stage {STEP}")

localrules: selected_step
rule selected_step:
    input: targets
