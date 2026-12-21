# ============================================================================
# Stage 02: Lightweight Alignment of Pre-Curated Quantitative Phenotypes
# Depends on Stage 01 final_clean.fam so sample order matches QC-locked panel
# ============================================================================


rule s02_build_phenotypes:
    input:
        impl = f"{SCRIPTS}/stage02/align_curated_phenotypes.py",
        review = f"{SCRIPTS}/stage02/phenotype_review.py",
        traits = config["input"]["traits_table"],
        herit = config["input"].get("heritability_table") or [],
        clean_fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        matrix = f"{S02_OUT}/traits.clean.tsv",
        herit = f"{S02_OUT}/traits_rep.varcor_Heritability.txt",
        stats = f"{S02_OUT}/traits_check.stats-pvalue.txt",
        audit = f"{S02_OUT}/phenotype_audit.json",
        pairs = f"{S02_OUT}/Trait_Pairs.tsv",
        cells = f"{S02_OUT}/Measurement_Review.tsv",
        shift_warn = f"{S02_OUT}/PHENOTYPE_SHIFT_WARNING.txt",
        gemma = expand(f"{S02_OUT}/traits_by_name/gemma.{{trait}}.txt", trait=GWAS_TRAITS),
        per_trait = expand(f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt", trait=ALL_EXPORT_TRAITS),
    params:
        herit_opt = "--heritability-table" if config["input"].get("heritability_table") else "",
        traits_csv = ",".join(GWAS_TRAITS),
        qei_only_csv = ",".join(t for t in ALL_EXPORT_TRAITS if t not in GWAS_TRAITS),
    log:
        f"{LOG_DIR}/stage02/s02_build_phenotypes.log",
    benchmark:
        f"{BENCH_DIR}/stage02/s02_build_phenotypes.tsv",
    threads: min(12, len(ALL_EXPORT_TRAITS))
    resources:
        mem_mb = 8000,
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S02_OUT}/traits_by_name $(dirname {log})
        {HOST_PY} {input.impl} \
            --traits-table {input.traits} \
            {params.herit_opt} {input.herit:q} \
            --clean-fam {input.clean_fam} \
            --traits-csv "{params.traits_csv}" \
            --qei-only-csv "{params.qei_only_csv}" \
            --workers {threads} --out-dir {S02_OUT} > {log} 2>&1
        """
