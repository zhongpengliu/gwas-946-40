# ============================================================================
# Stage 05: Multi-Locus Main-Effect GWAS [Camp B] per {trait}
# Full panel: rMVP FarmCPU (reuses Stage 04 mvp.geno) + Fast3VmrMLM (QTN)
# Shared Stage 01 30k panel: GAPIT-BLINK (CV=Q, PCA.total=0) + BLUPmrMLM
# ============================================================================


if M_SW.get("rmvp_farmcpu", True):
    rule s05_rmvp_farmcpu:
        input:
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            phe = f"{S02_OUT}/traits.clean.tsv",
            cmap = config["input"]["chrom_map"],
            q_rmvp = f"{S03_OUT}/covariates/q_rmvp.tsv",
            qc_json = f"{S01_OUT}/qc_metrics.json",
            geno_bin = f"{S04_OUT}/rmvp_mlm/mvp.geno.bin",
            geno_desc = f"{S04_OUT}/rmvp_mlm/mvp.geno.desc",
            geno_map = f"{S04_OUT}/rmvp_mlm/mvp.geno.map",
            geno_ind = f"{S04_OUT}/rmvp_mlm/mvp.geno.ind",
        output:
            sig = f"{T_S05}/rmvp_farmcpu/rmvp_farmcpu.sig.tsv",
            audit = f"{T_S05}/rmvp_farmcpu/farmcpu_audit.json",
            done = f"{T_S05}/rmvp_farmcpu/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            seed = SEED,
            outdir = f"{T_S05}/rmvp_farmcpu",
            precomp_dir = f"{S04_OUT}/rmvp_mlm",
        log:
            f"{LOG_DIR}/stage05/s05_rmvp_farmcpu_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_rmvp_farmcpu_{{trait}}.tsv",
        threads: 32
        resources:
            mem_mb = 24000,
            runtime=240,
            cpus_per_task = 32,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            export OMP_NUM_THREADS={threads}
            export OPENBLAS_NUM_THREADS=1
            {SING} Rscript {SCRIPTS}/stage05/run_rmvp_farmcpu.R \
                {params.precomp_dir} {input.phe} {input.cmap} \
                {input.q_rmvp} {wildcards.trait} {params.outdir} {params.seed} {params.precomp_dir} > {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage05/standardize_farmcpu.py \
                {params.outdir}/{wildcards.trait}.FarmCPU.csv {input.bim} {input.qc_json} \
                {output.sig} {output.audit} >> {log} 2>&1
            echo "FARMCPU_OK" > {output.done}
            """


if M_SW.get("fast3_qtn", True):
    rule s05_fast3_qtn:
        input:
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
        output:
            sig = f"{T_S05}/fast3_qtn/fast3_qtn.sig.tsv",
            manht = f"{T_S05}/fast3_qtn/fast3_qtn.manht.tsv",
            audit = f"{T_S05}/fast3_qtn/fast3_qtn_audit.json",
            done = f"{T_S05}/fast3_qtn/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S05}/fast3_qtn",
            env = RT["fast3_conda_env"],
            svpal = config["fast3"]["svpal"],
            svrad = config["fast3"]["svrad"],
            svmlod = config["fast3"]["svmlod"],
            seed = SEED,
        log:
            f"{LOG_DIR}/stage05/s05_fast3_qtn_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_fast3_qtn_{{trait}}.tsv",
        threads: config["fast3"]["n_threads"]
        resources:
            mem_mb = 16000,
            runtime = 1440,
            cpus_per_task = config["fast3"]["n_threads"],
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir}/raw $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage05/prep_fast3_pheno.py {input.fam} {input.phe} {wildcards.trait} {params.outdir}/phe.csv
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads}
            bash {SCRIPTS}/stage05/run_with_fast3_env.sh {SCRIPTS}/stage05/run_fast3_qtn.R \
                {S01_OUT}/{PRE}.final_clean {params.outdir}/phe.csv {params.outdir}/raw \
                {threads} {params.svpal} {params.svrad} {params.svmlod} {params.seed} > {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage05/standardize_fast3_qtn.py \
                --outdir {params.outdir}/raw --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "FAST3_QTN_OK" > {output.done}
            """


if M_SW.get("blink", True):
    rule s05_blink:
        input:
            bed = f"{S01_OUT}/{PRE}.ldprune_30k.bed",
            bim = f"{S01_OUT}/{PRE}.ldprune_30k.bim",
            fam = f"{S01_OUT}/{PRE}.ldprune_30k.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
            cmap = config["input"]["chrom_map"],
            q_gapit = f"{S03_OUT}/covariates/q_gapit.tsv",
        output:
            sig = f"{T_S05}/blink/blink.sig.tsv",
            manht = f"{T_S05}/blink/blink.manht.tsv",
            audit = f"{T_S05}/blink/blink_audit.json",
            done = f"{T_S05}/blink/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S05}/blink",
            seed = SEED,
        log:
            f"{LOG_DIR}/stage05/s05_blink_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_blink_{{trait}}.tsv",
        threads: 16
        resources:
            mem_mb = 16000,
            runtime = 360,
            cpus_per_task = 16,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            export PROJECT_R_LIBS="{R_LIBS_DIR}"
            export OMP_NUM_THREADS={threads}
            {BLINK_RSCRIPT} {SCRIPTS}/stage05/run_blink.R \
                {S01_OUT}/{PRE}.ldprune_30k {input.phe} {input.cmap} \
                {input.q_gapit} {wildcards.trait} {params.outdir} {params.seed} > {log} 2>&1
            echo "BLINK_OK" > {output.done}
            """


if M_SW.get("blupmrllm", True):
    rule s05_blupmrllm:
        input:
            bed = f"{S01_OUT}/{PRE}.ldprune_30k.bed",
            bim = f"{S01_OUT}/{PRE}.ldprune_30k.bim",
            fam = f"{S01_OUT}/{PRE}.ldprune_30k.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
        output:
            sig = f"{T_S05}/blupmrllm/blupmrllm.sig.tsv",
            manht = f"{T_S05}/blupmrllm/blupmrllm.manht.tsv",
            audit = f"{T_S05}/blupmrllm/blupmrllm_audit.json",
            done = f"{T_S05}/blupmrllm/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S05}/blupmrllm",
            env = RT["fast3_conda_env"],
            max_snps = config["qc"]["panel30k_max_snps"],
            lod = config["blupmrllm"]["cri_lod"],
            rad = config["blupmrllm"]["search_radius"],
            sel = config["blupmrllm"]["select_variable"],
            seed = SEED,
        log:
            f"{LOG_DIR}/stage05/s05_blupmrllm_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_blupmrllm_{{trait}}.tsv",
        threads: config["blupmrllm"]["n_threads"]
        resources:
            mem_mb = 24000,
            runtime=120,
            cpus_per_task = config["blupmrllm"]["n_threads"],
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir}/raw $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage05/prep_fast3_pheno.py {input.fam} {input.phe} {wildcards.trait} {params.outdir}/phe.raw.csv
            tr -d '\r' < {params.outdir}/phe.raw.csv | awk -F, 'NR==1 || ($2!="" && $2!="NA" && $2!="NaN" && $2!="nan")' > {params.outdir}/phe.csv
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads}
            Rscript {SCRIPTS}/stage05/prep_blup_num_geno.R \
                {S01_OUT}/{PRE}.ldprune_30k {params.outdir}/phe.csv {params.outdir}/geno_30k.num.csv {params.max_snps} > {log} 2>&1
            Rscript {SCRIPTS}/stage05/run_blupmrmlm.R \
                {params.outdir}/geno_30k.num.csv {params.outdir}/phe.csv {params.outdir}/raw \
                {threads} {params.lod} {params.rad} {params.sel} {params.seed} >> {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage05/standardize_blupmrllm.py \
                --search-root {params.outdir}/raw --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "BLUPMRMLM_OK" > {output.done}
            """
