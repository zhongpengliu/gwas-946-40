# ============================================================================
# Stage 03: Population Structure (ADMIXTURE), Kinship (K), PCA, Unified Q Adapters,
#           PopLDdecay Baseline & Representative Global LDBlockShow
# ============================================================================

S03_PCA = f"{S03_OUT}/covariates"
S03_KIN = f"{S03_OUT}/kinship"
S03_ADM = f"{S03_OUT}/admixture"
S03_LD  = f"{S03_OUT}/ld_decay"
S03_BLK = f"{S03_OUT}/ldblock"


rule s03_admixture_k:
    input:
        bed = f"{S01_OUT}/{PRE}.ld_core.bed",
        bim = f"{S01_OUT}/{PRE}.ld_core.bim",
        fam = f"{S01_OUT}/{PRE}.ld_core.fam",
    output:
        qmat = f"{S03_ADM}/{PRE}.ld_core.{{k}}.Q",
        pmat = f"{S03_ADM}/{PRE}.ld_core.{{k}}.P",
        alog = f"{S03_ADM}/admix.{{k}}.log",
    wildcard_constraints:
        k = "[0-9]+",
    params:
        seed = SEED,
    log:
        f"{LOG_DIR}/stage03/s03_admixture_k{{k}}.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_admixture_k{{k}}.tsv",
    threads: 10
    resources:
        mem_mb = 6000,
        runtime = 180,
    shell:
        r"""
        set -euo pipefail
        wdir="{S03_ADM}/work_k{wildcards.k}"
        mkdir -p {S03_ADM} $(dirname {log})
        mkdir "$wdir"
        cd "$wdir"
        ln -sf {input.bed} {PRE}.ld_core.bed
        ln -sf {input.bim} {PRE}.ld_core.bim
        ln -sf {input.fam} {PRE}.ld_core.fam
        {SING} admixture --cv -s {params.seed} -j{threads} {PRE}.ld_core.bed {wildcards.k} > {output.alog} 2>&1
        mv -f {PRE}.ld_core.{wildcards.k}.Q {output.qmat}
        mv -f {PRE}.ld_core.{wildcards.k}.P {output.pmat}
        cp -f {output.alog} {log}
        rm -rf "$wdir"
        """


rule s03_infer_subpop:
    input:
        impl = f"{SCRIPTS}/stage03/infer_subpop.R",
        qfiles = expand(f"{S03_ADM}/{PRE}.ld_core.{{k}}.Q", k=K_LIST),
        logs = expand(f"{S03_ADM}/admix.{{k}}.log", k=K_LIST),
        fam = f"{S01_OUT}/{PRE}.ld_core.fam",
    output:
        subpop = f"{S03_ADM}/sample_subpop.tsv",
        bestk = f"{S03_ADM}/admixture_bestK.tsv",
        inferred_pop = f"{S03_ADM}/structure.inferred.pop",
        cv_tsv = f"{S03_ADM}/admixture_cv_error.tsv",
        cv_pdf = f"{S03_ADM}/admixture_cv_error.pdf",
        grp_pdf = f"{S03_ADM}/admixture_orderedgroup.pdf",
    params:
        min_q = config["structure"]["subpop_min_q"],
    log:
        f"{LOG_DIR}/stage03/s03_infer_subpop.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_infer_subpop.tsv",
    threads: 2
    resources:
        mem_mb = 8000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {SING} Rscript {input.impl:q} {input.fam:q} {params.min_q} {S03_ADM:q} \
            {input.qfiles:q} {input.logs:q} > {log} 2>&1
        """


rule s03_kinship:
    input:
        clean_bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        clean_bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        clean_fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        gemma_kin = f"{S03_KIN}/kinship.sXX.txt",
        kin_ids = f"{S03_KIN}/kinship.ids.tsv",
    params:
        gemma_miss = config["qc"]["gemma_miss"],
    log:
        f"{LOG_DIR}/stage03/s03_kinship.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_kinship.tsv",
    threads: 12
    resources:
        runtime = 120,
    shell:
        r"""
        set -euo pipefail
        exec > {log:q} 2>&1
        # Standardized GEMMA kinship (-gk 2) on clean panel with dummy col6=1
        gk_dir="{S03_KIN}/gk_tmp"
        mkdir "$gk_dir"
        ln -sf {input.clean_bed} "$gk_dir/gk.bed"
        ln -sf {input.clean_bim} "$gk_dir/gk.bim"
        awk '{{print $1, $2, $3, $4, $5, 1}}' {input.clean_fam} > "$gk_dir/gk.fam"
        {SING} gemma -bfile "$gk_dir/gk" -gk 2 -miss {params.gemma_miss} -maf 0.01 -hwe 0 \
            -outdir {S03_KIN} -o kinship
        awk 'BEGIN{{OFS="\t"}} {{print $1,$2}}' "$gk_dir/gk.fam" > {output.kin_ids}
        rm -rf "$gk_dir"
        """


rule s03_pca:
    input:
        export_cov = f"{SCRIPTS}/stage03/export_covariates.py",
        clean_fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        ld_bed = f"{S01_OUT}/{PRE}.ld_core.bed",
        ld_bim = f"{S01_OUT}/{PRE}.ld_core.bim",
        ld_fam = f"{S01_OUT}/{PRE}.ld_core.fam",
    output:
        eigenvec = f"{S03_PCA}/plink_PCA.eigenvec",
        eigenval = f"{S03_PCA}/plink_PCA.eigenval",
        q_uni = f"{S03_PCA}/pca_covariates.tsv",
        q_emmax = f"{S03_PCA}/q_emmax.txt",
        q_gemma = f"{S03_PCA}/q_gemma.txt",
        q_rmvp = f"{S03_PCA}/q_rmvp.tsv",
        q_gapit = f"{S03_PCA}/q_gapit.tsv",
    params:
        cov_pcs = config["structure"]["pca_num_pcs"],
    log:
        f"{LOG_DIR}/stage03/s03_pca.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_pca.tsv",
    threads: 12
    resources:
        runtime = 120,
    shell:
        r"""
        set -euo pipefail
        exec > {log:q} 2>&1
        # Request the full spectrum: PC percentages need a whole-panel denominator.
        n_samples=$(awk 'NF {{n++}} END {{print n+0}}' {input.ld_fam:q})
        {SING} plink --bfile {S01_OUT}/{PRE}.ld_core --pca "$n_samples" \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S03_PCA}/plink_PCA

        # Export unified Q + exact tool adapters
        {HOST_PY} {input.export_cov:q} \
            --eigenvec {output.eigenvec} --fam {input.clean_fam} \
            --num-pcs {params.cov_pcs} --out-dir {S03_PCA}
        """


rule s03_plot_pca:
    input:
        plot_pca = f"{SCRIPTS}/stage03/plot_pca.R",
        inferred_pop = f"{S03_ADM}/structure.inferred.pop",
        eigenvec = f"{S03_PCA}/plink_PCA.eigenvec",
        eigenval = f"{S03_PCA}/plink_PCA.eigenval",
    output:
        pca_pdf = f"{S03_PCA}/pca.pc1_pc2.pdf",
        scree_pdf = f"{S03_PCA}/pca.scree.pdf",
    params:
        n_pcs = config["structure"]["pca_pcs"],
    log:
        f"{LOG_DIR}/stage03/s03_plot_pca.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_plot_pca.tsv",
    threads: 2
    resources:
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        exec > {log:q} 2>&1
        {SING} Rscript {input.plot_pca:q} \
            {input.eigenvec} {input.eigenval} {input.inferred_pop} {S03_PCA}/pca {params.n_pcs}
        """


rule s03_poplddecay:
    input:
        impl = f"{SCRIPTS}/stage03/run_poplddecay_parallel.py",
        plot_ld = f"{SCRIPTS}/stage03/plot_ld_decay.R",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        vcf_tbi = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
        chrom_map = config["input"]["chrom_map"],
    output:
        stat_gz = f"{S03_LD}/{PRE}.all.stat.gz",
        summary = f"{S03_LD}/ld_decay.summary.tsv",
        pdf = f"{S03_LD}/ld_decay.pdf",
        png = f"{S03_LD}/ld_decay.png",
    params:
        max_dist = config["structure"]["ld_decay_max_dist_kb"],
    log:
        f"{LOG_DIR}/stage03/s03_poplddecay.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_poplddecay.tsv",
    threads: 12
    resources:
        mem_mb = 24000,
        runtime = 240,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S03_LD} $(dirname {log})
        CHROMS=$(cut -f1 {input.chrom_map} | tr '\n' ' ')
        {HOST_PY} {input.impl:q} \
            --vcf {input.vcf_gz} --out-stat-gz {output.stat_gz} \
            --max-dist {params.max_dist} --chroms $CHROMS \
            --threads {threads} --sif {SIF} --bind {BIND} --container {CONTAINER} --tmpdir {TMPDIR} > {log} 2>&1
        {SING} Rscript {input.plot_ld:q} \
            {S03_LD}/ld_decay "All={output.stat_gz}" >> {log} 2>&1
        """


rule s03_global_ldblock:
    input:
        impl = f"{SCRIPTS}/ld_plot.py",
        index = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
    output:
        done = f"{S03_BLK}/global_ldblock.done",
    params:
        chrom = vcf_chrom(config, 1),
    log:
        f"{LOG_DIR}/stage03/s03_global_ldblock.log",
    benchmark:
        f"{BENCH_DIR}/stage03/s03_global_ldblock.tsv",
    threads: 4
    resources:
        mem_mb = 12000,
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S03_BLK} $(dirname {log})
        {HOST_PY} {input.impl:q} --vcf {input.vcf_gz:q} --region {params.chrom}:300000-350000 \
            --prefix {S03_BLK}/Chr1_300k_350k --done {output.done:q} \
            --command {SING} LDBlockShow > {log:q} 2>&1
        """
