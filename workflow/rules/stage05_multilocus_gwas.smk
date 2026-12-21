# ============================================================================
# Stage 05: Multi-Locus Main-Effect GWAS [Camp B] per {trait}
# Full: rMVP FarmCPU and optional Fast3. HD: BLINK and MLMM. Sparse: BLUPmrMLM.
# ============================================================================


if M_SW.get("rmvp_farmcpu", True):
    rule s05_rmvp_farmcpu:
        input:
            fit = f"{SCRIPTS}/stage05/run_rmvp_farmcpu.R",
            trait_reader = f"{SCRIPTS}/rmvp_traits.R",
            standardize = f"{SCRIPTS}/stage05/standardize_farmcpu.py",
            validation = f"{SCRIPTS}/stage05/stage05_io.py",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            phe = f"{S02_OUT}/traits.clean.tsv",
            cmap = config["input"]["chrom_map"],
            q_uni = f"{S03_OUT}/covariates/pca_covariates.tsv",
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
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            raw=$(mktemp -d "{params.outdir}/raw.XXXXXXXX")
            export OMP_NUM_THREADS={threads}
            export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
            {SING} Rscript {input.fit:q} \
                {params.precomp_dir} {input.phe} {input.cmap} \
                {input.q_uni} {wildcards.trait} "$raw" {params.seed} {params.precomp_dir} {threads} > {log} 2>&1
            {HOST_PY} {input.standardize:q} \
                "$raw/{wildcards.trait}.FarmCPU.csv" {input.bim} {input.qc_json} \
                {output.sig} {output.audit} >> {log} 2>&1
            echo "FARMCPU_OK" > {output.done}
            """


if M_SW["fast3_qtn"]:
    rule s05_fast3_qtn:
        input:
            prep = f"{SCRIPTS}/stage05/prep_fast3_pheno.py",
            wrapper = f"{SCRIPTS}/stage05/run_with_fast3_env.sh",
            fit = f"{SCRIPTS}/stage05/run_fast3_qtn.R",
            calibration = f"{SCRIPTS}/stage05/fast3_calibration.R",
            scale_impl = f"{SCRIPTS}/stage05/fast3_scale.R",
            null_model = f"{SCRIPTS}/stage05/fast3_null.R",
            scan = f"{SCRIPTS}/stage05/fast3_scan.R",
            standardize = f"{SCRIPTS}/stage05/standardize_fast3_qtn.py",
            fit_contract = f"{PROJ}/workflow/fast3.py",
            validation = f"{SCRIPTS}/stage05/stage05_io.py",
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
        output:
            sig = f"{T_S05}/fast3_qtn/fast3_qtn.sig.tsv",
            withheld = f"{T_S05}/fast3_qtn/fast3_qtn.withheld.tsv",
            manht = f"{T_S05}/fast3_qtn/fast3_qtn.manht.tsv",
            audit = f"{T_S05}/fast3_qtn/fast3_qtn_audit.json",
            scale = f"{T_S05}/fast3_qtn/null_fit_scale_probe.tsv",
            done = f"{T_S05}/fast3_qtn/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S05}/fast3_qtn",
            env = RT["fast3_conda_env"],
            calibration = config["fast3"]["calibration"],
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
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            raw=$(mktemp -d "{params.outdir}/raw.XXXXXXXX")
            {HOST_PY} {input.prep:q} {input.fam} {input.phe} {wildcards.trait} {params.outdir}/phe.csv > {log} 2>&1
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
            bash {input.wrapper:q} {input.fit:q} \
                {S01_OUT}/{PRE}.final_clean {params.outdir}/phe.csv "$raw" \
                {threads} {params.svpal} {params.svrad} {params.svmlod} {params.seed} {params.calibration} {output.scale:q} >> {log} 2>&1
            {HOST_PY} {input.standardize:q} \
                --outdir "$raw" --calibration {params.calibration} --bim {input.bim} --min-lod {params.svmlod} --trait {wildcards.trait:q} \
                --fit-log {log:q} --out-withheld {output.withheld:q} \
                --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "FAST3_QTN_OK" > {output.done}
            """


if M_SW["blink"]:
    rule s05_blink:
        input:
            reader = f"{SCRIPTS}/stage05/gapit_input.R",
            contract = f"{PROJ}/workflow/gapit.py",
            fit = f"{SCRIPTS}/stage05/run_blink.R",
            standardize = f"{SCRIPTS}/stage05/standardize_blink.py",
            validation = f"{SCRIPTS}/stage05/stage05_io.py",
            qc_json = SCAN_QC,
            bed = HD + ".bed",
            bim = HD + ".bim",
            fam = HD + ".fam",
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
        threads: 8
        resources:
            mem_mb = 16000,
            runtime = 360,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            raw=$(mktemp -d "{params.outdir}/raw.XXXXXXXX")
            export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads}
            {BLINK_RSCRIPT:q} --vanilla {input.fit:q} \
                {HD:q} {input.phe} {input.cmap} \
                {input.q_gapit} {wildcards.trait} "$raw" {params.seed} {R_LIBS_DIR:q} {input.reader:q} > {log} 2>&1
            {HOST_PY} {input.standardize:q} \
                --raw "$raw" --bim {input.bim} --trait {wildcards.trait} --qc-json {input.qc_json} \
                --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "BLINK_OK" > {output.done}
            """


if M_SW["mlmm"]:
    rule s05_mlmm:
        input:
            reader = f"{SCRIPTS}/stage05/gapit_input.R",
            contract = f"{PROJ}/workflow/gapit.py",
            fit = f"{SCRIPTS}/stage05/run_mlmm.R",
            standardize = f"{SCRIPTS}/stage05/standardize_mlmm.py",
            validation = f"{SCRIPTS}/stage05/stage05_io.py",
            qc_json = SCAN_QC,
            bed = HD + ".bed",
            bim = HD + ".bim",
            fam = HD + ".fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
            kin = f"{S03_OUT}/kinship/kinship.sXX.txt",
            ids = f"{S03_OUT}/kinship/kinship.ids.tsv",
            q_gapit = f"{S03_OUT}/covariates/q_gapit.tsv",
        output:
            sig = f"{T_S05}/mlmm/mlmm.sig.tsv",
            manht = f"{T_S05}/mlmm/mlmm.manht.tsv",
            audit = f"{T_S05}/mlmm/mlmm_audit.json",
            done = f"{T_S05}/mlmm/done",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S05}/mlmm",
            seed = SEED,
        log:
            f"{LOG_DIR}/stage05/s05_mlmm_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_mlmm_{{trait}}.tsv",
        threads: 8
        resources:
            mem_mb = 16000,
            runtime = 480,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            raw=$(mktemp -d "{params.outdir}/raw.XXXXXXXX")
            export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads}
            {BLINK_RSCRIPT:q} --vanilla {input.fit:q} \
                {HD:q} {input.phe:q} {input.q_gapit:q} \
                {input.kin:q} {input.ids:q} {wildcards.trait:q} "$raw" {params.seed} {R_LIBS_DIR:q} {input.reader:q} > {log} 2>&1
            {HOST_PY} {input.standardize:q} \
                --raw "$raw" --bim {input.bim} --trait {wildcards.trait} --qc-json {input.qc_json} \
                --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "MLMM_OK" > {output.done}
            """


if M_SW.get("blupmrllm", True):
    rule s05_blupmrllm:
        input:
            model = f"{SCRIPTS}/stage05/blup_model.R",
            fit = f"{SCRIPTS}/stage05/run_blupmrmlm.R",
            local_workers = f"{SCRIPTS}/local_workers.R",
            standardize = f"{SCRIPTS}/stage05/standardize_blupmrllm.py",
            validation = f"{SCRIPTS}/stage05/stage05_io.py",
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
            seed = SEED,
        log:
            f"{LOG_DIR}/stage05/s05_blupmrllm_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage05/s05_blupmrllm_{{trait}}.tsv",
        threads: config["blupmrllm"]["n_threads"]
        resources:
            mem_mb = 24000,
            runtime=120,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            raw=$(mktemp -d "{params.outdir}/raw.XXXXXXXX")
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads}
            Rscript {input.fit:q} \
                {input.model:q} {S01_OUT}/{PRE}.ldprune_30k {input.phe:q} {wildcards.trait} "$raw" \
                {params.max_snps} {params.lod} {params.rad} {params.seed} {threads} > {log} 2>&1
            {HOST_PY} {input.standardize:q} \
                --search-root "$raw" --bim {input.bim} --min-lod {params.lod} \
                --out-sig {output.sig} --out-manht {output.manht} --out-audit {output.audit} >> {log} 2>&1
            echo "BLUPMRMLM_OK" > {output.done}
            """
