# ============================================================================
# Stage 04: Single-Locus LMM Backbone Scans [Camp A]
# Models: rMVP MLM, GEMMA LMM, EMMAX (K), EMMAX_cov (Q+K) using unified Q
# ============================================================================

S04_STD = f"{S04_OUT}/std"
S04_FIG = f"{S04_OUT}/figures"


rule s04_emmax_prep:
    input:
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        tped = f"{S04_OUT}/emmax/emmax_input.tped",
        tfam = f"{S04_OUT}/emmax/emmax_input.tfam",
        kin = f"{S04_OUT}/emmax/kinship.BN.kinf",
    log:
        f"{LOG_DIR}/stage04/s04_emmax_prep.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_emmax_prep.tsv",
    threads: 8
    resources:
        mem_mb = 32000,
        runtime = 240,
        cpus_per_task = 8,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/emmax $(dirname {log})
        {SING} plink --bfile {S01_OUT}/{PRE}.final_clean \
            --recode 12 transpose --output-missing-genotype 0 \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S04_OUT}/emmax/emmax_input > {log} 2>&1
        {SING} emmax-kin-intel64 -v -d 10 -o {output.kin} {S04_OUT}/emmax/emmax_input >> {log} 2>&1
        """


rule s04_emmax_trait:
    input:
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        tped = f"{S04_OUT}/emmax/emmax_input.tped",
        tfam = f"{S04_OUT}/emmax/emmax_input.tfam",
        kin = f"{S04_OUT}/emmax/kinship.BN.kinf",
        q_emmax = f"{S03_OUT}/covariates/q_emmax.txt",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        gwas_k = f"{S04_STD}/emmax.{{trait}}.gwas.tsv",
        sig_k = f"{S04_STD}/emmax.{{trait}}.sig.tsv",
        lam_k = f"{S04_STD}/emmax.{{trait}}.lambda.json",
        gwas_qk = f"{S04_STD}/emmax_cov.{{trait}}.gwas.tsv",
        sig_qk = f"{S04_STD}/emmax_cov.{{trait}}.sig.tsv",
        lam_qk = f"{S04_STD}/emmax_cov.{{trait}}.lambda.json",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage04/s04_emmax_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_emmax_{{trait}}.tsv",
    threads: 2
    resources:
        mem_mb = 8000,
        runtime=180,
        cpus_per_task = 2,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/emmax {S04_STD} $(dirname {log})
        pheno_sort="{S04_OUT}/emmax/trait.{wildcards.trait}.sort.txt"
        awk 'NR==FNR{{A[$1]=$2; next}} {{val=($2 in A)?A[$2]:"NA"; print $1"\t"$2"\t"val}}' \
            {input.trait_file} {input.tfam} > "$pheno_sort"

        {SING} emmax-intel64 -v -d 10 -t {S04_OUT}/emmax/emmax_input -p "$pheno_sort" -k {input.kin} \
            -o {S04_OUT}/emmax/emmax.{wildcards.trait} > {log} 2>&1
        {HOST_PY} {input.standardizer:q} \
            --model emmax --trait {wildcards.trait} \
            --raw-file {S04_OUT}/emmax/emmax.{wildcards.trait}.ps \
            --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas_k} --out-sig {output.sig_k} --out-lambda {output.lam_k} >> {log} 2>&1

        {SING} emmax-intel64 -v -d 10 -t {S04_OUT}/emmax/emmax_input -p "$pheno_sort" -c {input.q_emmax} -k {input.kin} \
            -o {S04_OUT}/emmax/emmax_cov.{wildcards.trait} >> {log} 2>&1
        {HOST_PY} {input.standardizer:q} \
            --model emmax_cov --trait {wildcards.trait} \
            --raw-file {S04_OUT}/emmax/emmax_cov.{wildcards.trait}.ps \
            --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas_qk} --out-sig {output.sig_qk} --out-lambda {output.lam_qk} >> {log} 2>&1
        """


rule s04_gemma_trait:
    input:
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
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
    log:
        f"{LOG_DIR}/stage04/s04_gemma_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_gemma_{{trait}}.tsv",
    threads: 4
    resources:
        mem_mb = 12000,
        runtime=240,
        cpus_per_task = 4,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/gemma {S04_STD} $(dirname {log})
        tdir="{S04_OUT}/gemma/work_{wildcards.trait}"
        rm -rf "$tdir" && mkdir -p "$tdir"
        ln -sf {input.bed} "$tdir/geno.bed"
        ln -sf {input.bim} "$tdir/geno.bim"
        awk 'NR==FNR{{P[$1]=$2; next}} {{val=($2 in P)?P[$2]:"NA"; print $1, $2, $3, $4, $5, val}}' \
            {input.trait_file} {input.fam} > "$tdir/geno.fam"

        {SING} gemma -bfile "$tdir/geno" -k {input.kin} -c {input.q_gemma} \
            -lmm 1 -miss {params.gemma_miss} -maf 0.01 -hwe 0 \
            -outdir {S04_OUT}/gemma -o gemma_lmm.{wildcards.trait} > {log} 2>&1
        rm -rf "$tdir"

        {HOST_PY} {input.standardizer:q} \
            --model gemma_lmm --trait {wildcards.trait} \
            --gemma-log {output.gemma_log} --trait-file {input.trait_file} \
            --raw-file {output.assoc} --bim {input.bim} --qc-json {input.qc_json} \
            --out-gwas {output.gwas} --out-sig {output.sig} --out-lambda {output.lam} >> {log} 2>&1
        """


rule s04_rmvp_mlm_all_traits:
    input:
        impl = f"{SCRIPTS}/stage04/run_rmvp_mlm.R",
        standardizer = f"{SCRIPTS}/stage04/standardize_gwas.py",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        phe = f"{S02_OUT}/traits.clean.tsv",
        cmap = config["input"]["chrom_map"],
        q_rmvp = f"{S03_OUT}/covariates/q_rmvp.tsv",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        gwas = expand(f"{S04_STD}/rmvp_mlm.{{trait}}.gwas.tsv", trait=GWAS_TRAITS),
        sig = expand(f"{S04_STD}/rmvp_mlm.{{trait}}.sig.tsv", trait=GWAS_TRAITS),
        lam = expand(f"{S04_STD}/rmvp_mlm.{{trait}}.lambda.json", trait=GWAS_TRAITS),
        geno_bin = f"{S04_OUT}/rmvp_mlm/mvp.geno.bin",
        geno_desc = f"{S04_OUT}/rmvp_mlm/mvp.geno.desc",
        geno_map = f"{S04_OUT}/rmvp_mlm/mvp.geno.map",
        geno_ind = f"{S04_OUT}/rmvp_mlm/mvp.geno.ind",
    params:
        traits_csv = ",".join(GWAS_TRAITS),
        seed = SEED,
    log:
        f"{LOG_DIR}/stage04/s04_rmvp_mlm.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_rmvp_mlm.tsv",
    threads: 48
    resources:
        mem_mb = 32000,
        runtime=720,
        cpus_per_task = 48,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_OUT}/rmvp_mlm {S04_STD} $(dirname {log})
        export OMP_NUM_THREADS={threads}
        export OPENBLAS_NUM_THREADS=1
        {SING} bcftools view -O v -o {S04_OUT}/rmvp_mlm/clean_num.vcf {input.vcf_gz}
        {SING} Rscript {input.impl:q} \
            {S04_OUT}/rmvp_mlm/clean_num.vcf {input.phe} {input.cmap} \
            {input.q_rmvp} "{params.traits_csv}" {S04_OUT}/rmvp_mlm {params.seed} > {log} 2>&1
        rm -f {S04_OUT}/rmvp_mlm/clean_num.vcf

        for tr in {GWAS_TRAITS}; do
            {HOST_PY} {input.standardizer:q} \
                --model rmvp_mlm --trait "$tr" \
                --raw-file {S04_OUT}/rmvp_mlm/"$tr".MLM.csv \
                --bim {input.bim} --qc-json {input.qc_json} \
                --out-gwas {S04_STD}/rmvp_mlm."$tr".gwas.tsv \
                --out-sig {S04_STD}/rmvp_mlm."$tr".sig.tsv \
                --out-lambda {S04_STD}/rmvp_mlm."$tr".lambda.json >> {log} 2>&1
        done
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
    threads: 2
    resources:
        mem_mb = 8000,
        runtime = 60,
        cpus_per_task = 2,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {HOST_PY} {input.aggregate:q} --inputs {input.lams} --out {output.qc_tsv} > {log} 2>&1
        {HOST_PY} {input.overview:q} \
            --lambda-qc {output.qc_tsv} --std-dir {S04_STD} \
            --traits-csv "{params.traits_csv}" --models-csv "{params.models_csv}" \
            --out {output.overview} >> {log} 2>&1
        """


rule s04_plot_trait:
    input:
        impl = f"{SCRIPTS}/stage04/gwas_plot_and_sig.R",
        gwas = [f"{S04_STD}/{m}.{{trait}}.gwas.tsv" for m in CAMP_A_ENABLED],
        qc_json = f"{S01_OUT}/qc_metrics.json",
    output:
        qq_png = [f"{S04_FIG}/{m}.{{trait}}_qq.png" for m in CAMP_A_ENABLED],
        manht_png = [f"{S04_FIG}/{m}.{{trait}}_manhattan.png" for m in CAMP_A_ENABLED],
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage04/s04_plot_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage04/s04_plot_{{trait}}.tsv",
    threads: 2
    resources:
        mem_mb = 16000,
        runtime = 60,
        cpus_per_task = 2,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S04_FIG} $(dirname {log})
        BONF=$({HOST_PY} -c "import json; print(json.load(open('{input.qc_json}'))['bonf_p'])")
        SUGG=$({HOST_PY} -c "import json; print(json.load(open('{input.qc_json}'))['sugg_p'])")
        : > {log}
        for m in {CAMP_A_ENABLED}; do
            {SING} Rscript {input.impl:q} \
                {S04_STD}/"$m".{wildcards.trait}.gwas.tsv \
                {S04_FIG}/"$m".{wildcards.trait} "$BONF" "$SUGG" >> {log} 2>&1
        done
        """
