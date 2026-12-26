# ============================================================================
# Stage 09: Targeted Statistical Fine-Mapping, Local LDBlockShow,
#           Raw Unimputed Depth + Complete-Case Check, and Conditional LMM per {trait}
# ============================================================================

S09_MATCHED = config["finemapping"]["input_mode"] == "matched"

rule s09_susie_inf_finemap:
    input:
        trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        impl = f"{SCRIPTS}/stage09/run_susie_inf_psd.py",
        solver = f"{SCRIPTS}/stage09/variance_profile.py",
        model_impl = f"{SCRIPTS}/stage09/matched_ld.py",
        gemma_reader = f"{SCRIPTS}/stage04/standardize_gwas.py",
        kin = f"{S03_OUT}/kinship/kinship.sXX.txt" if S09_MATCHED else [],
        cov = f"{S03_OUT}/covariates/q_gemma.txt" if S09_MATCHED else [],
        gemma_log = f"{S04_OUT}/gemma/gemma_lmm.{{trait}}.log.txt" if S09_MATCHED else [],
        gemma_pheno = f"{S02_OUT}/traits_by_name/gemma.{{trait}}.txt" if S09_MATCHED else [],
        windows = f"{T_S08}/tier12_windows.tsv",
        gwas = f"{S04_STD}/{SUSIE_SOURCE_MODEL}.{{trait}}.gwas.tsv",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        summary = f"{T_S09}/susie_inf/susie_summary.json",
        pips = f"{T_S09}/susie_inf/susie_all_pips.tsv",
        cs = f"{T_S09}/susie_inf/susie_credible_sets.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    params:
        susie_dir = RT["susie_inf_dir"],
        mode = config["finemapping"]["input_mode"],
        batch = os.path.basename(os.path.dirname(OUT)),
        model_args = lambda wildcards, input: [
            "--kin", input.kin, "--covariates", input.cov,
            "--gemma-log", input.gemma_log, "--gemma-pheno", input.gemma_pheno,
        ] if S09_MATCHED else [],
        L = config["finemapping"]["L"],
        cov = config["finemapping"]["coverage"],
        pur = config["finemapping"]["purity"],
        solver = config["finemapping"]["solver"],
        method = config["finemapping"]["method"],
        meansq = config["finemapping"]["meansq"],
        min_maf = config["finemapping"]["min_maf"],
        outdir = f"{T_S09}/susie_inf",
    log:
        f"{LOG_DIR}/stage09/s09_susie_inf_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage09/s09_susie_inf_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: config["finemapping"]["n_threads"]
    resources:
        mem_mb = 24000,
        runtime = 360,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --workers {threads} \
            --windows-tsv {input.windows} --gwas-tsv {input.gwas} \
            --batch {params.batch:q} --input-mode {params.mode} {params.model_args:q} \
            --bfile {S01_OUT}/{PRE}.final_clean --qc-json {input.qc_json} \
            --trait-file "{input.trait_file}" \
            --susie-dir {params.susie_dir} --plink {HOST_PLINK} \
            --L {params.L} --coverage {params.cov} --purity {params.pur} \
            --solver {params.solver} --method {params.method} --meansq {params.meansq} --min-maf {params.min_maf} \
            --out-dir {params.outdir} > {log} 2>&1
        """


rule s09_local_ldblock:
    input:
        impl = f"{SCRIPTS}/stage09/run_local_ldblock.py",
        config_file = "config/config.yaml",
        plot = f"{SCRIPTS}/ld_plot.py",
        index = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
        windows = f"{T_S08}/tier12_windows.tsv",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
    output:
        manifest = f"{T_S09}/ldblock/ldblock_manifest.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    params:
        max_plots = config["finemapping"]["max_ldblock_plots"],
        outdir = f"{T_S09}/ldblock",
    log:
        f"{LOG_DIR}/stage09/s09_local_ldblock_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage09/s09_local_ldblock_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: config["finemapping"]["n_threads"]
    resources:
        mem_mb = 16000,
        runtime = 240,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --threads {threads} \
            --config {input.config_file:q} --windows-tsv {input.windows} --vcf-gz {input.vcf_gz} \
            --sif {SIF} --bind {BIND} --container {CONTAINER} --max-plots {params.max_plots} \
            --out-dir {params.outdir} --out-manifest {output.manifest} > {log} 2>&1
        """


rule s09_lead_depth_and_complete_case:
    input:
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        impl = f"{SCRIPTS}/stage09/audit_lead_peaks.py",
        config_file = "config/config.yaml",
        depth_helper = f"{SCRIPTS}/vcf_depth.py",
        raw_vcf = f"{S01_OUT}/{PRE}.keep.vcf.gz",
        raw_tbi = f"{S01_OUT}/{PRE}.keep.vcf.gz.tbi",
        kin = f"{S03_OUT}/kinship/kinship.sXX.txt",
        q_gemma = f"{S03_OUT}/covariates/q_gemma.txt",
        gwas_gemma = f"{S04_STD}/gemma_lmm.{{trait}}.gwas.tsv",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        phe = f"{S02_OUT}/traits.clean.tsv",
    output:
        depth = f"{T_S09}/audit/lead_raw_depth_audit.tsv",
        cc = f"{T_S09}/audit/complete_case_sensitivity.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage09/s09_lead_depth_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage09/s09_lead_depth_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: config["finemapping"]["n_threads"]
    resources:
        mem_mb = 4000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.depth}) $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --workers {threads} \
            --config {input.config_file:q} --master-qtl {input.master} --raw-vcf {input.raw_vcf} \
            --clean-fam {input.fam} --pheno-tsv {input.phe} \
            --kin {input.kin} --q-gemma {input.q_gemma} --gwas-gemma {input.gwas_gemma} \
            --primary-trait {wildcards.trait} --sif {SIF} --bind {BIND} --container {CONTAINER} \
            --out-depth {output.depth} --out-cc {output.cc} > {log} 2>&1
        """


rule s09_conditional_lmm:
    input:
        impl = f"{SCRIPTS}/stage09/run_conditional_lmm.py",
        split = f"{SCRIPTS}/stage09/split_checks.py",
        raw_tbi = f"{S01_OUT}/{PRE}.keep.vcf.gz.tbi",
        config_file = "config/config.yaml",
        master = f"{T_S08}/Master_QTL_Consensus.tsv",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        kin = f"{S03_OUT}/kinship/kinship.sXX.txt",
        q_gemma = f"{S03_OUT}/covariates/q_gemma.txt",
        gemma_pheno = f"{S02_OUT}/traits_by_name/gemma.{{trait}}.txt",
        gwas_gemma = f"{S04_STD}/gemma_lmm.{{trait}}.gwas.tsv",
        depth_helper = f"{SCRIPTS}/vcf_depth.py",
        raw_vcf = f"{S01_OUT}/{PRE}.keep.vcf.gz",
    output:
        summary = f"{T_S09}/conditional/conditional_lmm_summary.tsv",
        split = f"{T_S09}/conditional/split_signal_conditional.tsv",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage09/s09_conditional_lmm_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage09/s09_conditional_lmm_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: config["finemapping"]["n_threads"]
    resources:
        mem_mb = 12000,
        runtime = 240,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.summary}) $(dirname {log})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --workers {threads} \
            --config {input.config_file} --master-qtl {input.master} \
            --bfile {S01_OUT}/{PRE}.final_clean --kin {input.kin} \
            --q-gemma {input.q_gemma} --gemma-pheno {input.gemma_pheno} \
            --gwas-gemma {input.gwas_gemma} \
            --raw-vcf {input.raw_vcf} --sif {SIF} --bind {BIND} --container {CONTAINER} \
            --out {output.summary} --out-split {output.split} > {log} 2>&1
        """
