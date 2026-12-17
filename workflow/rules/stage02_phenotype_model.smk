# ============================================================================
# Stage 02: Lightweight Alignment of Pre-Curated 946 Multi-Trait Phenotypes
# Depends on Stage 01 final_clean.fam so sample order matches QC-locked panel
# ============================================================================


rule s02_build_phenotypes:
    input:
        impl = f"{SCRIPTS}/stage02/align_curated_phenotypes.py",
        traits = config["input"]["traits_table"],
        herit = config["input"]["heritability_table"],
        clean_fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        matrix = f"{S02_OUT}/traits.clean.tsv",
        herit = f"{S02_OUT}/traits_rep.varcor_Heritability.txt",
        stats = f"{S02_OUT}/traits_check.stats-pvalue.txt",
        audit = f"{S02_OUT}/phenotype_audit.json",
        shift_warn = f"{S02_OUT}/PHENOTYPE_SHIFT_WARNING.txt",
        per_trait = expand(f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt", trait=ALL_EXPORT_TRAITS),
    params:
        traits_csv = ",".join(GWAS_TRAITS),
        qei_only_csv = ",".join(t for t in ALL_EXPORT_TRAITS if t not in GWAS_TRAITS),
    log:
        f"{LOG_DIR}/stage02/s02_build_phenotypes.log",
    benchmark:
        f"{BENCH_DIR}/stage02/s02_build_phenotypes.tsv",
    threads: 2
    resources:
        mem_mb = 8000,
        runtime = 30,
        cpus_per_task = 2,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S02_OUT}/traits_by_name $(dirname {log})
        {HOST_PY} {input.impl} \
            --traits-table {input.traits} \
            --heritability-table {input.herit} \
            --clean-fam {input.clean_fam} \
            --traits-csv "{params.traits_csv}" \
            --qei-only-csv "{params.qei_only_csv}" \
            --out-dir {S02_OUT} > {log} 2>&1
        """
