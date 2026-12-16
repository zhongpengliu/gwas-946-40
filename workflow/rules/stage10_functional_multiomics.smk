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
        cpus_per_task = 4,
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
            {SING} java -Xmx12g -jar /opt/snpEff/snpEff.jar build \
                -c ./snpEff.config -gff3 -noCheckCds -noCheckProtein -v msu7 > {log} 2>&1
        )
        """


rule s10_snpeff_annotate_tier12:
    input:
        cfg = f"{S10_DB}/snpEff.config",
        db = f"{S10_DB}/data/msu7/snpEffectPredictor.bin",
        bed = f"{T_S08}/tier12_all.bed",
        vcf_gz = f"{S01_OUT}/{PRE}.final_clean.vcf.gz",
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
        cpus_per_task = 4,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        bash {SCRIPTS}/stage10/run_tier12_snpeff.sh \
            "{SIF}" "{BIND}" {input.bed} {input.vcf_gz} \
            {S10_DB} $(dirname {output.ann_vcf})/work {output.ann_vcf} > {log} 2>&1
        """


rule s10_ricepilaf_score:
    input:
        impl = f"{SCRIPTS}/stage10/run_ricepilaf_summary.py",
        windows = f"{T_S08}/tier12_windows.tsv",
    output:
        top_genes = f"{T_S10}/ricepilaf/ricepilaf_top_genes.tsv",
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
        outdir = f"{T_S10}/ricepilaf",
    log:
        f"{LOG_DIR}/stage10/s10_ricepilaf_{DOWNSTREAM_TAG}_{{trait}}.log",
    benchmark:
        f"{BENCH_DIR}/stage10/s10_ricepilaf_{DOWNSTREAM_TAG}_{{trait}}.tsv",
    threads: config["ricepilaf"]["n_threads"]
    resources:
        mem_mb = 49152,
        runtime = 720,
        cpus_per_task = config["ricepilaf"]["n_threads"],
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir}/by_interval $(dirname {log})
        set +u
        source {CONDA_SH}
        conda activate {params.env}
        set -u
        python {SCRIPTS}/stage10/run_ricepilaf_summary.py \
            --install-dir {params.install_dir} --windows-tsv {input.windows} \
            --network {params.net} --algorithm {params.alg} \
            --module-size {params.msize} --top-n {params.top_n} \
            --out-dir {params.outdir} > {log} 2>&1
        """
