# Cross-trait candidate table. Stage 11 is sufficient, no publication metadata required.
rule s13_candidates:
    input:
        impl = f"{SCRIPTS}/stage13/candidate_review.py",
        cfg = "config/config.yaml",
        masters = expand(f"{T_S08}/Master_QTL_Consensus.tsv", trait=GWAS_TRAITS),
        genes = expand(f"{T_S11}/Top_Candidate_Genes_Per_QTL.tsv", trait=GWAS_TRAITS),
        tests = expand(f"{T_S11}/Top_Gene_Haplotype_Contrasts.tsv", trait=GWAS_TRAITS),
    output:
        table = f"{OUT}/Stage13_Candidates/Candidates.tsv",
        coverage = f"{OUT}/Stage13_Candidates/Trait_Coverage.tsv",
    params:
        traits = GWAS_TRAITS,
    log:
        f"{LOG_DIR}/stage13/candidates.log",
    threads: min(12, len(GWAS_TRAITS))
    resources:
        mem_mb = 2000,
        runtime = 30,
    shell:
        r"""
        {HOST_PY:q} {input.impl:q} --workers {threads} --traits {params.traits:q} --root {OUT:q}/traits \
            --tag {DOWNSTREAM_TAG:q} --config {input.cfg:q} --coverage {output.coverage:q} --out {output.table:q} > {log:q} 2>&1
        """
