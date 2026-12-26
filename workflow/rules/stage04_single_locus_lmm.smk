# ============================================================================
# Stage 04: Single-Locus LMM Backbone Scans [Camp A]
# Models: rMVP MLM, GEMMA LMM, EMMAX (K), EMMAX_cov (Q+K) using unified Q
# ============================================================================

S04_FIG = f"{S04_OUT}/figures"


BY_CHROM = config["gemma"]["mode"] == "chromosome"
BED_SPLIT = f"{S04_OUT}/panel_by_chromosome"
EMMAX_SPLIT = f"{S04_OUT}/emmax/parts"

if BY_CHROM or M_SW["emmax"] or M_SW["emmax_cov"]:
    rule s04_chromosome_panel:
        input:
            impl = f"{SCRIPTS}/stage04/split_chromosomes.py",
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        output:
            parts = directory(BED_SPLIT),
        log:
            f"{LOG_DIR}/stage04/s04_chromosome_panel.log",
        benchmark:
            f"{BENCH_DIR}/stage04/s04_chromosome_panel.tsv",
        threads: 4
        resources:
            runtime = 60,
        shell:
            r"""
            {HOST_PY} {input.impl:q} --bfile {S01_OUT}/{PRE}.final_clean \
                --dest {output.parts:q} --workers {threads} > {log:q} 2>&1
            """


rule s04_emmax_prep:
    input:
        impl = f"{SCRIPTS}/stage04/prepare_emmax.py",
        panel = BED_SPLIT,
    output:
        tped = f"{S04_OUT}/emmax/emmax_input.tped",
        tfam = f"{S04_OUT}/emmax/emmax_input.tfam",
        parts = temp(directory(EMMAX_SPLIT)),
        kin = f"{S04_OUT}/emmax/kinship.BN.kinf",
    log:
        f"{LOG_DIR}/stage04/s04_emmax_prep.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_emmax_prep.tsv",
    threads: 12
    resources:
        runtime = 240,
    shell:
        r"""
        set -euo pipefail
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --panel {input.panel:q} --parts {output.parts:q} \
            --out {S04_OUT}/emmax/emmax_input --workers {threads} --command {SING} plink > {log:q} 2>&1
        {SING} emmax-kin-intel64 -v -d 10 -o {output.kin} {S04_OUT}/emmax/emmax_input >> {log:q} 2>&1
        """


rule s04_emmax_trait:
    input:
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        impl = f"{SCRIPTS}/stage04/run_emmax.py",
        parts = EMMAX_SPLIT,
        tfam = f"{S04_OUT}/emmax/emmax_input.tfam",
        kin = f"{S04_OUT}/emmax/kinship.BN.kinf",
        q_emmax = f"{S03_OUT}/covariates/q_emmax.txt",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        gwas = f"{S04_STD}/{{emodel}}.{{trait}}.gwas.tsv",
        sig = f"{S04_STD}/{{emodel}}.{{trait}}.sig.tsv",
        lam = f"{S04_STD}/{{emodel}}.{{trait}}.lambda.json",
    wildcard_constraints:
        trait = TRAIT_REGEX,
        emodel = "emmax|emmax_cov",
    params:
        check = lambda w: "--require-se" if SUSIE_SOURCE_MODEL == w.emodel else "",
        cov = lambda w, input: ["-c", input.q_emmax] if w.emodel == "emmax_cov" else [],
        prefix = f"{S04_OUT}/emmax/{{emodel}}.{{trait}}",
    log:
        f"{LOG_DIR}/stage04/s04_{{emodel}}.{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_{{emodel}}.{{trait}}.tsv",
    threads: 12
    resources:
        mem_mb = 8000,
        runtime=180,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/emmax {S04_STD} $(dirname {log})
        # K and Q+K read the same TPED but never write to the same phenotype file or log.
        pheno_sort="{params.prefix}.sort.txt"
        awk 'NR==FNR{{A[$1]=$2; next}} {{val=($2 in A)?A[$2]:"NA"; print $1"\t"$2"\t"val}}' \
            {input.trait_file} {input.tfam} > "$pheno_sort"
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} --parts {input.parts:q} --bim {input.bim:q} --workers {threads} \
            --out {params.prefix:q} --command {SING} emmax-intel64 -v -d 10 -p "$pheno_sort" \
            {params.cov:q} -k {input.kin:q} > {log:q} 2>&1
        {HOST_PY} {input.standardizer:q} \
            --model {wildcards.emodel} {params.check} --trait {wildcards.trait} \
            --raw-file {params.prefix}.ps --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas} --out-sig {output.sig} --out-lambda {output.lam} >> {log} 2>&1
        """


rule s04_gemma_trait:
    input:
        impl = f"{SCRIPTS}/stage04/run_gemma.py",
        parts = BED_SPLIT if BY_CHROM else [],
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        gemma_pheno = f"{S02_OUT}/traits_by_name/gemma.{{trait}}.txt",
        kin = f"{S03_OUT}/kinship/kinship.sXX.txt",
        q_gemma = f"{S03_OUT}/covariates/q_gemma.txt",
        trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        gemma_log = f"{S04_OUT}/gemma/gemma_lmm.{{trait}}.log.txt",
        assoc = f"{S04_OUT}/gemma/gemma_lmm.{{trait}}.assoc.txt",
        gwas = f"{S04_STD}/gemma_lmm.{{trait}}.gwas.tsv",
        sig = f"{S04_STD}/gemma_lmm.{{trait}}.sig.tsv",
        lam = f"{S04_STD}/gemma_lmm.{{trait}}.lambda.json",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    params:
        gemma_miss = config["qc"]["gemma_miss"],
        null_opt = "--require-null" if config["finemapping"]["input_mode"] == "matched" else "",
        panel = ["--parts", BED_SPLIT] if BY_CHROM else ["--bfile", f"{S01_OUT}/{PRE}.final_clean"],
    log:
        f"{LOG_DIR}/stage04/s04_gemma_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_gemma_{{trait}}.tsv",
    threads: 12 if BY_CHROM else 2
    resources:
        mem_mb = 12000,
        runtime=240,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/gemma {S04_STD} $(dirname {log})
        # Use the aligned single-column phenotype so a real -9 stays in the analysis.
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {HOST_PY} {input.impl:q} {params.panel:q} -p {input.gemma_pheno} \
            --trait-file {input.trait_file} -k {input.kin} -c {input.q_gemma} \
            -miss {params.gemma_miss} --workers {threads} {params.null_opt} \
            --out {S04_OUT}/gemma/gemma_lmm.{wildcards.trait} --command {SING} gemma > {log:q} 2>&1

        {HOST_PY} {input.standardizer:q} \
            --model gemma_lmm --trait {wildcards.trait} \
            --gemma-log {output.gemma_log} --trait-file {input.trait_file} \
            --raw-file {output.assoc} --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas} --out-sig {output.sig} --out-lambda {output.lam} >> {log} 2>&1
        """


# Only the rMVP import needs canonical chromosome labels. Preserve marker IDs and panel files.
S04_RENAME = "".join(f"{name}\tChr{number}\n"
                     for number, name in config.get("panel_contigs", {}).get("clean", {}).items()
                     if name != f"Chr{number}")

rule s04_rmvp_prepare:
    input:
        impl = f"{SCRIPTS}/stage04/prepare_rmvp.R",
        trait_reader = f"{SCRIPTS}/rmvp_traits.R",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        phe = f"{S02_OUT}/traits.clean.tsv",
        q_rmvp = f"{S03_OUT}/covariates/q_rmvp.tsv",
    output:
        shared = f"{S04_OUT}/rmvp_mlm/mlm_inputs.rds",
        geno_bin = f"{S04_OUT}/rmvp_mlm/mvp.geno.bin",
        geno_desc = f"{S04_OUT}/rmvp_mlm/mvp.geno.desc",
        geno_map = f"{S04_OUT}/rmvp_mlm/mvp.geno.map",
        geno_ind = f"{S04_OUT}/rmvp_mlm/mvp.geno.ind",
    params:
        traits_csv = ",".join(GWAS_TRAITS),
        rename = S04_RENAME,
    log:
        f"{LOG_DIR}/stage04/s04_rmvp_prepare.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_rmvp_prepare.tsv",
    threads: 12
    resources:
        mem_mb = 42000,
        runtime = 720,
    shell:
        r"""
        set -euo pipefail
        export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        rename={params.rename:q}
        operation=(view)
        if [[ -n "$rename" ]]; then
            printf '%s' "$rename" > {S04_OUT}/rmvp_mlm/chromosomes.tsv
            operation=(annotate --rename-chrs {S04_OUT}/rmvp_mlm/chromosomes.tsv)
        fi
        {SING} bcftools "${{operation[@]}}" --threads "$(({threads} - 1))" -O v -o {S04_OUT}/rmvp_mlm/clean_num.vcf {input.vcf_gz:q}
        {SING} Rscript {input.impl:q} \
            {S04_OUT}/rmvp_mlm/clean_num.vcf {input.phe} \
            {input.q_rmvp} "{params.traits_csv}" {S04_OUT}/rmvp_mlm {SEED} {threads} > {log} 2>&1
        rm -f {S04_OUT}/rmvp_mlm/clean_num.vcf
        """


rule s04_rmvp_mlm_trait:
    input:
        impl = f"{SCRIPTS}/stage04/run_rmvp_mlm.R",
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        shared = f"{S04_OUT}/rmvp_mlm/mlm_inputs.rds",
        geno_bin = f"{S04_OUT}/rmvp_mlm/mvp.geno.bin",
        geno_desc = f"{S04_OUT}/rmvp_mlm/mvp.geno.desc",
        geno_map = f"{S04_OUT}/rmvp_mlm/mvp.geno.map",
        geno_ind = f"{S04_OUT}/rmvp_mlm/mvp.geno.ind",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        raw = f"{S04_OUT}/rmvp_mlm/{{trait}}.MLM.csv",
        gwas = f"{S04_STD}/rmvp_mlm.{{trait}}.gwas.tsv",
        sig = f"{S04_STD}/rmvp_mlm.{{trait}}.sig.tsv",
        lam = f"{S04_STD}/rmvp_mlm.{{trait}}.lambda.json",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage04/s04_rmvp_mlm_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_rmvp_mlm_{{trait}}.tsv",
    threads: 12
    resources:
        mem_mb = 42000,
        runtime = 720,
    shell:
        r"""
        set -euo pipefail
        export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        {SING} Rscript {input.impl:q} {S04_OUT}/rmvp_mlm {wildcards.trait} \
            {SEED} {threads} {output.raw:q} > {log:q} 2>&1
        {HOST_PY} {input.standardizer:q} --model rmvp_mlm --trait {wildcards.trait} \
            --raw-file {output.raw:q} --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas} --out-sig {output.sig} --out-lambda {output.lam} >> {log:q} 2>&1
        """


rule s04_lambda_qc:
    input:
        overview = f"{SCRIPTS}/stage04/summarize_all_traits_overview.py",
        aggregate = f"{SCRIPTS}/stage04/aggregate_lambda_qc.py",
        lams = expand(f"{S04_STD}/{{model}}.{{trait}}.lambda.json", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
        sigs = expand(f"{S04_STD}/{{model}}.{{trait}}.sig.tsv", model=CAMP_A_ENABLED, trait=GWAS_TRAITS),
    output:
        qc_tsv = f"{S04_OUT}/gwas_lambda_qc.tsv",
        overview = f"{S04_OUT}/AllTraits_CampA_Overview.tsv",
    params:
        traits_csv = ",".join(GWAS_TRAITS),
        models_csv = ",".join(CAMP_A_ENABLED),
    log:
        f"{LOG_DIR}/stage04/s04_lambda_qc.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_lambda_qc.tsv",
    threads: min(8, len(GWAS_TRAITS) * len(CAMP_A_ENABLED))
    resources:
        mem_mb = 8000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {HOST_PY} {input.aggregate:q} --inputs {input.lams} --workers {threads} --out {output.qc_tsv} > {log} 2>&1
        {HOST_PY} {input.overview:q} \
            --lambda-qc {output.qc_tsv} --std-dir {S04_STD} \
            --traits-csv "{params.traits_csv}" --models-csv "{params.models_csv}" \
            --workers {threads} --out {output.overview} >> {log} 2>&1
        """


rule s04_plot_trait:
    input:
        impl = f"{SCRIPTS}/stage04/gwas_plot_and_sig.R",
        gwas = f"{S04_STD}/{{model}}.{{trait}}.gwas.tsv",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        qq_png = f"{S04_FIG}/{{model}}.{{trait}}_qq.png",
        manht_png = f"{S04_FIG}/{{model}}.{{trait}}_manhattan.png",
    wildcard_constraints:
        trait = TRAIT_REGEX,
        model = "|".join(CAMP_A_ENABLED),
    log:
        f"{LOG_DIR}/stage04/s04_plot_{{model}}.{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_plot_{{model}}.{{trait}}.tsv",
    threads: 2
    resources:
        mem_mb = 16000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_FIG} $(dirname {log})
        BONF=$({HOST_PY} -c "import json; print(json.load(open('{input.qc_json}'))['bonf_p'])")
        SUGG=$({HOST_PY} -c "import json; print(json.load(open('{input.qc_json}'))['sugg_p'])")
        {SING} Rscript {input.impl:q} {input.gwas:q} \
            {S04_FIG}/{wildcards.model}.{wildcards.trait} "$BONF" "$SUGG" > {log:q} 2>&1
        """
