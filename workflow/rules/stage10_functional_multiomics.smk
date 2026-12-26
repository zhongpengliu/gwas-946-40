# ============================================================================
# Stage 10: Shared SnpEff DB + Targeted Tier 1/2 Annotation & RicePilaf per {trait}
# ============================================================================

S10_DB = f"{S10_SNPEFF_DB}/db"


rule s10_snpeff_build_db:
    input:
        fasta = config["input"]["ref_fasta"],
        gff3 = config["input"]["ref_gff3"],
    output:
        cfg = f"{S10_DB}/snpEff.config",
        db = f"{S10_DB}/data/msu7/snpEffectPredictor.bin",
    log:
        f"{LOG_DIR}/stage10/s10_snpeff_build_db.log",
    benchmark:
        f"{BENCH_DIR}/stage10/s10_snpeff_build_db.tsv",
    threads: 4
    resources:
        mem_mb = 16000,
        runtime = 90,
    shell:
        r"""
        set -euo pipefail
        mkdir -p {S10_DB}/data/msu7 $(dirname {log})
        {SING} cp /opt/snpEff/snpEff.config {output.cfg}
        printf "\n# MSU7 rice reference\nmsu7.genome : msu7\n" >> {output.cfg}
        cp -f {input.fasta} {S10_DB}/data/msu7/sequences.fa
        cp -f {input.gff3} {S10_DB}/data/msu7/genes.gff
        (
            cd {S10_DB}
            {SING} java -XX:ActiveProcessorCount={threads} -Xmx12g -jar /opt/snpEff/snpEff.jar build \
                -c ./snpEff.config -gff3 -noCheckCds -noCheckProtein -v msu7 > {log} 2>&1
        )
        """


# Compute site-only annotations once per panel chromosome for all Stage15 views.
# Separate files preserve the exact original Stage11 evidence domain.
with open(config["input"]["chrom_map"]) as mapping:
    PANEL_CHROM = {number: chrom for chrom, number in (line.split() for line in mapping if line.strip())}

rule s10_annotate_panel:
    input:
        impl = f"{SCRIPTS}/stage10/annotate_panel.sh",
        cfg = f"{S10_DB}/snpEff.config",
        db = f"{S10_DB}/data/msu7/snpEffectPredictor.bin",
        vcf = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        tbi = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
    output:
        ann = f"{S10_SNPEFF_DB}/panel/Chr{{number}}.ann.vcf.gz",
        index = f"{S10_SNPEFF_DB}/panel/Chr{{number}}.ann.vcf.gz.tbi",
    params:
        chrom = lambda wc: PANEL_CHROM[wc.number],
    log:
        f"{LOG_DIR}/stage10/s10_panel_Chr{{number}}.log",
    threads: 4
    shell:
        r"""
        set -euo pipefail
        bash {input.impl:q} {SIF:q} {BIND:q} {S10_DB:q} {input.vcf:q} \
            {params.chrom:q} {output.ann:q} {threads} {CONTAINER:q} > {log:q} 2>&1
        """


# Extract trait-specific windows while the shared SnpEff database is built.
rule s10_extract_tier12:
    input:
        bed = f"{T_S08}/tier12_all.bed",
        vcf = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
        tbi = f"{S01_OUT}/{PRE}.final_clean.vcf.gz.tbi",
    output:
        vcf = f"{T_S10}/snpeff/work/tier12.vcf",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    params:
        readers = lambda wildcards, threads: threads - 1,
    log:
        f"{LOG_DIR}/stage10/s10_extract_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage10/s10_extract_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 4
    resources:
        runtime = 60,
    shell:
        r"""
        set -euo pipefail
        exec 2> {log:q}
        if [ -s {input.bed:q} ]; then
            {SING} bcftools view --threads {params.readers} -R {input.bed:q} -Ov -o {output.vcf:q} {input.vcf:q}
        else
            {SING} bcftools view -h {input.vcf:q} > {output.vcf:q}
        fi
        """


rule s10_snpeff_annotate_tier12:
    input:
        cfg = f"{S10_DB}/snpEff.config",
        db = f"{S10_DB}/data/msu7/snpEffectPredictor.bin",
        bed = f"{T_S08}/tier12_all.bed",
        vcf = f"{T_S10}/snpeff/work/tier12.vcf",
        impl = f"{SCRIPTS}/stage10/run_tier12_snpeff.sh",
    output:
        ann_vcf = f"{T_S10}/snpeff/tier12_all.ann.vcf",
    wildcard_constraints:
        trait = TRAIT_REGEX,
    log:
        f"{LOG_DIR}/stage10/s10_snpeff_annotate_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage10/s10_snpeff_annotate_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: 4
    resources:
        mem_mb = 16000,
        runtime = 120,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        bash {input.impl:q} {SIF:q} {BIND:q} {input.bed:q} {input.vcf:q} \
            {S10_DB:q} {output.ann_vcf:q} {threads} {CONTAINER:q} > {log:q} 2>&1
        """


if M_SW.get("ricepilaf", True):
    rule s10_ricepilaf_score:
        input:
            impl = f"{SCRIPTS}/stage10/run_ricepilaf_summary.py",
            windows = f"{T_S08}/tier12_windows.tsv",
        output:
            top_genes = f"{T_S10}/ricepilaf/ricepilaf_top_genes.tsv",
            ties = f"{T_S10}/ricepilaf/ricepilaf_boundary_ties.tsv",
            done = f"{T_S10}/ricepilaf/ricepilaf.done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            install_dir = RT["ricepilaf_dir"],
            env = RT["ricepilaf_conda_env"],
            net = config["ricepilaf"]["coexpression_network"],
            alg = config["ricepilaf"]["coexpression_algorithm"],
            msize = config["ricepilaf"]["coexpression_module_size"],
            top_n = config["ricepilaf"]["top_n"],
            evidence_top_n = config["gene_prioritization"]["dim4_ricepilaf_top_n"],
            outdir = f"{T_S10}/ricepilaf",
        log:
            f"{LOG_DIR}/stage10/s10_ricepilaf_{DOWNSTREAM_TAG}_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage10/s10_ricepilaf_{DOWNSTREAM_TAG}_{{trait}}.tsv",
        threads: config["ricepilaf"]["n_threads"]
        resources:
            mem_mb = 16000,
            runtime = 720,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir}/by_interval $(dirname {log})
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
            python {input.impl:q} --workers {threads} \
                --install-dir {params.install_dir} --windows-tsv {input.windows} \
                --network {params.net} --algorithm {params.alg} \
                --module-size {params.msize} --top-n {params.top_n} --evidence-top-n {params.evidence_top_n} \
                --out-dir {params.outdir} > {log} 2>&1
            """
