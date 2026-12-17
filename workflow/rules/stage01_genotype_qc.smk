# ============================================================================
# Stage 01: Sample Alignment, Raw Unimputed VCF Preservation, Decoupled Sample QC,
#           Inbred Selfing Variant QC (--geno 0.25), Shared 30k Panel & Dynamic M
# ============================================================================

S01_RAW = f"{S01_OUT}/01.raw_subset"
S01_SMP = f"{S01_OUT}/02.sample_qc"
S01_VAR = f"{S01_OUT}/03.variant_qc"


rule s01_align_samples_pre_qc:
    input:
        impl = f"{SCRIPTS}/stage01/align_samples_pre_qc.py",
        keep_list = config["input"]["keep_samples_list"],
        traits = config["input"]["traits_table"],
    output:
        aligned = f"{S01_RAW}/aligned_samples.list",
        completeness = f"{S01_RAW}/sample_pheno_completeness.tsv",
        audit = f"{S01_RAW}/sample_alignment_audit.tsv",
    params:
        traits_csv = ",".join(GWAS_TRAITS),
    log:
        f"{LOG_DIR}/stage01/s01_align_samples_pre_qc.log",
    benchmark:
        f"{BENCH_DIR}/stage01/s01_align_samples_pre_qc.tsv",
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 20,
        cpus_per_task = 1,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S01_RAW} $(dirname {log})
        {HOST_PY} {input.impl:q} \
            --keep-samples {input.keep_list} \
            --traits-table {input.traits} --traits-csv {params.traits_csv:q} \
            --out-samples {output.aligned} \
            --out-completeness {output.completeness} \
            --out-audit {output.audit} > {log} 2>&1
        """


# 按映射表拆分，按数字顺序合并，避免 Chr10 排在 Chr2 前面。
S01_SPLIT = f"{S01_RAW}/parts"
with open(config["input"]["chrom_map"]) as map_file:
    S01_MAP = [row.split() for row in map_file if row.strip()]
S01_CHROMS = [chrom for chrom, number in S01_MAP]
if (not S01_CHROMS or len(set(S01_CHROMS)) != len(S01_CHROMS)
        or any(not re.fullmatch(r"[A-Za-z0-9_-]+", c) for c in S01_CHROMS)
        or [int(n) for c, n in S01_MAP] != list(range(1, len(S01_MAP)+1))):
    raise ValueError("需要唯一染色体名，映射到连续的 1..N")


rule s01_chrom:
    input:
        impl = f"{SCRIPTS}/stage01/filter_chrom.py",
        vcf = config["input"]["vcf"],
        vcf_index = config["input"]["vcf"] + (".csi" if os.path.isfile(config["input"]["vcf"] + ".csi") else ".tbi"),
        aligned = f"{S01_RAW}/aligned_samples.list",
        chrom_map = config["input"]["chrom_map"],
    output:
        vcf = temp(f"{S01_SPLIT}/{{chrom}}.vcf.gz"),
        counts = temp(f"{S01_SPLIT}/{{chrom}}.counts"),
        bed = temp(f"{S01_SPLIT}/{{chrom}}.bed"),
        bim = temp(f"{S01_SPLIT}/{{chrom}}.bim"),
        fam = temp(f"{S01_SPLIT}/{{chrom}}.fam"),
    params:
        prefix = f"{S01_SPLIT}/{{chrom}}",
        scratch_kb = int(config["qc"].get("scratch_min_kb", 45000000)),
        compress = lambda wildcards, threads: max(1, threads-5),
    log:
        f"{LOG_DIR}/stage01/s01_{{chrom}}.log",
    benchmark:
        f"{BENCH_DIR}/stage01/s01_{{chrom}}.tsv",
    threads: 14
    resources:
        mem_mb = 7000,
        runtime = 180,
        cpus_per_task = 14,
    shell:
        r"""
        set -euo pipefail
        exec 2> {log:q}
        # 每条染色体只读一次。数字版仅供本节点 PLINK 使用，异常退出也清理自己的大临时文件。
        # 提前检查节点暂存空间，避免处理大染色体时写满磁盘。
        test "$(df -Pk /tmp | awk 'END{{print $4}}')" -gt {params.scratch_kb} || {{ echo "Insufficient node scratch space" >&2; exit 1; }}
        numeric=$(mktemp /tmp/r946.{wildcards.chrom}.XXXXXXXX.vcf)
        trap 'rm -f -- "$numeric"' EXIT
        {SING} bcftools view --threads 2 -S {input.aligned:q} -r {wildcards.chrom:q} -m2 -M2 -v snps -Ov {input.vcf:q} \
          | {HOST_PY} {input.impl:q} {wildcards.chrom:q} {input.chrom_map:q} "$numeric" {output.counts:q} \
          | {SING} bgzip -l 1 -@ {params.compress} -c > {output.vcf:q}
        {SING} plink --vcf "$numeric" --double-id --keep-allele-order --allow-extra-chr \
            --memory 4096 --threads {threads} --make-bed --out {params.prefix:q} >> {log:q} 2>&1
        """


rule s01_extract_raw_vcf:
    input:
        impl = f"{SCRIPTS}/stage01/merge_raw.py",
        chrom_map = config["input"]["chrom_map"],
        vcfs = expand(f"{S01_SPLIT}/{{chrom}}.vcf.gz", chrom=S01_CHROMS),
        parts = expand(f"{S01_SPLIT}/{{chrom}}.{{ext}}", chrom=S01_CHROMS, ext=["counts","bed","bim","fam"]),
    output:
        filter_counts = f"{S01_RAW}/vcf_filter_counts.tsv",
        keep_vcf = f"{S01_OUT}/{PRE}.keep.vcf.gz",
        keep_tbi = f"{S01_OUT}/{PRE}.keep.vcf.gz.tbi",
        raw_bed = f"{S01_RAW}/{PRE}.raw.bed",
        raw_bim = f"{S01_RAW}/{PRE}.raw.bim",
        raw_fam = f"{S01_RAW}/{PRE}.raw.fam",
    log:
        f"{LOG_DIR}/stage01/s01_extract_raw_vcf.log",
    benchmark:
        f"{BENCH_DIR}/stage01/s01_extract_raw_vcf.tsv",
    threads: 16
    resources:
        mem_mb = 8000,
        runtime = 180,
        cpus_per_task = 16,
    shell:
        r"""
        set -euo pipefail
        exec > {log:q} 2>&1
        {SING} bcftools concat --naive -Oz -o {output.keep_vcf:q} {input.vcfs:q}
        {SING} bcftools index --threads {threads} --tbi {output.keep_vcf:q}
        {HOST_PY} {input.impl:q} {S01_SPLIT} {S01_RAW}/{PRE}.raw {input.chrom_map:q} {output.filter_counts:q}
        test "$({SING} bcftools index -n {output.keep_vcf:q})" -eq "$(wc -l < {output.raw_bim:q})"
        """


rule s01_sample_qc_decoupled:
    input:
        impl = f"{SCRIPTS}/stage01/qc_sample_filter.py",
        missing_plot = f"{SCRIPTS}/stage01/qc_missing_plot.R",
        het_plot = f"{SCRIPTS}/stage01/qc_sample_het_plot.R",
        raw_bed = f"{S01_RAW}/{PRE}.raw.bed",
        raw_bim = f"{S01_RAW}/{PRE}.raw.bim",
        raw_fam = f"{S01_RAW}/{PRE}.raw.fam",
        completeness = f"{S01_RAW}/sample_pheno_completeness.tsv",
    output:
        clean_samples = f"{S01_SMP}/{PRE}.clean.samples.list",
        fail_all = f"{S01_SMP}/{PRE}.fail.samples",
        summary = f"{S01_SMP}/{PRE}.sample_qc_summary.tsv",
        pdf_smiss = f"{S01_SMP}/{PRE}.sample_missing.pdf",
        pdf_vmiss = f"{S01_SMP}/{PRE}.variant_missing.pdf",
        pdf_het = f"{S01_SMP}/{PRE}.sample_het.pdf",
    params:
        core_geno = config["qc"]["sample_core_geno"],
        core_maf = config["qc"]["sample_core_maf"],
        ld_w = config["qc"]["ld_window"],
        ld_s = config["qc"]["ld_step"],
        ld_r = config["qc"]["ld_r2"],
        max_miss = config["qc"]["sample_max_missing"],
        het_fold = config["qc"]["sample_het_sd_fold"],
        het_hard = str(config["qc"].get("sample_het_hard_max", "None")),
        pihat = config["qc"]["sample_ibd_pihat_min"],
        enable = str(config["qc"].get("enable_sample_filter", True)).lower(),
    log:
        f"{LOG_DIR}/stage01/s01_sample_qc_decoupled.log",
    benchmark:
        f"{BENCH_DIR}/stage01/s01_sample_qc_decoupled.tsv",
    threads: 16
    resources:
        mem_mb = 32000,
        runtime = 120,
        cpus_per_task = 16,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S01_SMP} $(dirname {log})

        # Invariant core panel (--geno 0.10 --maf 0.05) decoupled from downstream variant --geno
        {SING} plink --bfile {S01_RAW}/{PRE}.raw \
            --geno {params.core_geno} --maf {params.core_maf} \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --make-bed --out {S01_SMP}/core

        {SING} plink --bfile {S01_SMP}/core \
            --missing --het --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_SMP}/core_stats

        {SING} plink --bfile {S01_SMP}/core \
            --indep-pairwise {params.ld_w} {params.ld_s} {params.ld_r} \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_SMP}/core_ld

        {SING} plink --bfile {S01_SMP}/core \
            --extract {S01_SMP}/core_ld.prune.in \
            --genome --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_SMP}/core_ibd

        {HOST_PY} {input.impl:q} \
            --imiss {S01_SMP}/core_stats.imiss \
            --het {S01_SMP}/core_stats.het \
            --genome {S01_SMP}/core_ibd.genome \
            --completeness {input.completeness} \
            --out-prefix {S01_SMP}/{PRE} \
            --max-missing {params.max_miss} \
            --het-sd-fold {params.het_fold} \
            --het-hard-max "{params.het_hard}" \
            --pihat-min {params.pihat} \
            --enable-filter {params.enable} > {log} 2>&1

        het_cut=$(cat {S01_SMP}/{PRE}.het_cutoff.txt)
        {SING} Rscript {input.missing_plot:q} \
            {S01_SMP}/core_stats.lmiss {S01_SMP}/core_stats.imiss {S01_SMP}/{PRE} {params.max_miss} {params.core_geno}
        {SING} Rscript {input.het_plot:q} \
            {output.summary} "$het_cut" {output.pdf_het}
        """


rule s01_variant_qc_and_panels:
    input:
        impl = f"{SCRIPTS}/stage01/filter_selfing_variants.py",
        metrics = f"{SCRIPTS}/stage01/build_qc_metrics.py",
        raw_bed = f"{S01_RAW}/{PRE}.raw.bed",
        raw_bim = f"{S01_RAW}/{PRE}.raw.bim",
        raw_fam = f"{S01_RAW}/{PRE}.raw.fam",
        clean_samples = f"{S01_SMP}/{PRE}.clean.samples.list",
        chrom_map = config["input"]["chrom_map"],
    output:
        clean_bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        clean_bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        clean_fam = f"{S01_OUT}/{PRE}.final_clean.fam",
        clean_vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        clean_vcf_tbi = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
        ld_core_bed = f"{S01_OUT}/{PRE}.ld_core.bed",
        ld_core_bim = f"{S01_OUT}/{PRE}.ld_core.bim",
        ld_core_fam = f"{S01_OUT}/{PRE}.ld_core.fam",
        panel30k_bed = f"{S01_OUT}/{PRE}.ldprune_30k.bed",
        panel30k_bim = f"{S01_OUT}/{PRE}.ldprune_30k.bim",
        panel30k_fam = f"{S01_OUT}/{PRE}.ldprune_30k.fam",
        var_stats = f"{S01_VAR}/variant_qc_stats.tsv",
        f_dist = f"{S01_VAR}/variant_f_distribution.tsv",
        qc_json = f"{S01_OUT}/qc_metrics.json",
    params:
        v_geno = config["qc"]["variant_max_missing"],
        v_maf = config["qc"]["variant_min_maf"],
        max_ohet = config["qc"]["variant_max_obs_het"],
        min_hom = config["qc"]["variant_min_hom_minor"],
        min_f = config["qc"]["variant_min_inbreeding_f"],
        ld_w = config["qc"]["ld_window"],
        ld_s = config["qc"]["ld_step"],
        ld_r = config["qc"]["ld_r2"],
        p30_w = config["qc"]["panel30k_ld_window"],
        p30_s = config["qc"]["panel30k_ld_step"],
        p30_r = config["qc"]["panel30k_ld_r2"],
        p30_n = config["qc"]["panel30k_max_snps"],
        meff_w = config["qc"]["meff_ld_window"],
        meff_s = config["qc"]["meff_ld_step"],
        meff_r = config["qc"]["meff_ld_r2"],
        bonf_a = config["qc"]["bonferroni_alpha"],
        sugg_a = config["qc"]["suggestive_alpha"],
        seed = SEED,
    log:
        f"{LOG_DIR}/stage01/s01_variant_qc_and_panels.log",
    benchmark:
        f"{BENCH_DIR}/stage01/s01_variant_qc_and_panels.tsv",
    threads: 32
    resources:
        mem_mb = 24000,
        runtime = 240,
        cpus_per_task = 32,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S01_VAR} $(dirname {log})

        # 1) Apply clean sample list + missingness + MAF + biallelic filter
        {SING} plink --bfile {S01_RAW}/{PRE}.raw \
            --keep {input.clean_samples} \
            --geno {params.v_geno} --maf {params.v_maf} \
            --biallelic-only strict \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --make-bed --out {S01_VAR}/step1

        # PLINK 1.9 writes --freqx and --missing before --geno/--maf in one invocation.
        # Read the filtered BED explicitly so the audit and the tested panel agree.
        {SING} plink --bfile {S01_VAR}/step1 --freqx --missing \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_VAR}/step1_qc

        # 2) Selfing-crop variant filter: O(HET)<=0.20, N_Hom_Minor>=3, F>=0.20
        {HOST_PY} {input.impl:q} \
            --frqx {S01_VAR}/step1_qc.frqx \
            --lmiss {S01_VAR}/step1_qc.lmiss \
            --max-ohet {params.max_ohet} \
            --min-hom-minor {params.min_hom} \
            --min-f {params.min_f} \
            --out-snplist {S01_VAR}/keep_variants.snplist \
            --out-stats {output.var_stats} \
            --out-fdist {output.f_dist} > {log} 2>&1

        # 3) Export final clean PLINK + MSU7 Chr1..Chr12 VCF.gz
        {SING} plink --bfile {S01_VAR}/step1 \
            --extract {S01_VAR}/keep_variants.snplist \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --make-bed --recode vcf-iid --out {S01_VAR}/final_tmp

        # The two files must describe exactly the same ordered marker set.
        awk '{{print $2}}' {S01_VAR}/final_tmp.bim | cmp - {S01_VAR}/keep_variants.snplist
        mv -f {S01_VAR}/final_tmp.bed {output.clean_bed}
        mv -f {S01_VAR}/final_tmp.bim {output.clean_bim}
        mv -f {S01_VAR}/final_tmp.fam {output.clean_fam}

        awk 'BEGIN{{OFS="\t"}}
             NR==FNR {{rev[$2]=$1; next}}
             /^##contig=<ID=/ {{for(num in rev){{sub("##contig=<ID="num",","##contig=<ID="rev[num]","); sub("##contig=<ID="num">","##contig=<ID="rev[num]">")}} print; next}}
             /^#/ {{print; next}}
             {{if($1 in rev) $1=rev[$1]; print}}' \
            {input.chrom_map} {S01_VAR}/final_tmp.vcf \
            | {SING} bgzip -@ {threads} -c > {output.clean_vcf_gz}.tmp
        mv -f {output.clean_vcf_gz}.tmp {output.clean_vcf_gz}
        {SING} bcftools index --threads {threads} --tbi --force {output.clean_vcf_gz}
        rm -f {S01_VAR}/final_tmp.vcf {S01_VAR}/step1.bed {S01_VAR}/step1.bim {S01_VAR}/step1.fam

        # 4) Core LD panel for Stage 03 Structure & PCA
        {SING} plink --bfile {S01_OUT}/{PRE}.final_clean \
            --indep-pairwise {params.ld_w} {params.ld_s} {params.ld_r} \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_VAR}/ld_core_prune
        {SING} plink --bfile {S01_OUT}/{PRE}.final_clean \
            --extract {S01_VAR}/ld_core_prune.prune.in \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --make-bed --out {S01_OUT}/{PRE}.ld_core

        # 5) Deterministic shared 30k panel (--seed 2026) for BLINK / BLUPmrMLM / REMMAX
        {HOST_PLINK} --bfile {S01_OUT}/{PRE}.final_clean \
            --indep-pairwise {params.p30_w} {params.p30_s} {params.p30_r} \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_VAR}/p30k_prune
        KEEP_30K={S01_VAR}/p30k_prune.prune.in
        N_PRUNE=$(wc -l < "$KEEP_30K")
        if [ "$N_PRUNE" -gt {params.p30_n} ]; then
            {HOST_PLINK} --bfile {S01_OUT}/{PRE}.final_clean \
                --extract "$KEEP_30K" --thin-count {params.p30_n} --seed {params.seed} \
                --keep-allele-order --allow-extra-chr --threads {threads} \
                --make-just-bim --out {S01_VAR}/p30k_thin
            awk '{{print $2}}' {S01_VAR}/p30k_thin.bim > {S01_VAR}/p30k_thin.snplist
            KEEP_30K={S01_VAR}/p30k_thin.snplist
        fi
        {HOST_PLINK} --bfile {S01_OUT}/{PRE}.final_clean \
            --extract "$KEEP_30K" --keep-allele-order --allow-extra-chr --threads {threads} \
            --make-bed --out {S01_OUT}/{PRE}.ldprune_30k

        # 6) Effective independent markers M_eff reference
        {SING} plink --bfile {S01_OUT}/{PRE}.final_clean \
            --indep-pairwise {params.meff_w} {params.meff_s} {params.meff_r} \
            --keep-allele-order --allow-extra-chr --threads {threads} \
            --out {S01_VAR}/meff_prune

        # 7) Atomic dynamic qc_metrics.json
        {HOST_PY} {input.metrics:q} \
            --final-bim {output.clean_bim} \
            --final-fam {output.clean_fam} \
            --meff-prune-in {S01_VAR}/meff_prune.prune.in \
            --panel30k-bim {output.panel30k_bim} \
            --geno-cut {params.v_geno} \
            --bonf-alpha {params.bonf_a} \
            --sugg-alpha {params.sugg_a} \
            --seed {params.seed} \
            --out-json {output.qc_json} >> {log} 2>&1
        """
