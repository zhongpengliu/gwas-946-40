# ============================================================================
# Stage 06: Haplotype Block Delimitation & Non-Additive Interaction [Camp C]
# Per {trait}: BPEA (haplotype delimitation), REMMAX (30k AA); Fast3 QEI disabled by default
# ============================================================================

if USE_BPEA:
    rule s06_bpea:
        input:
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            gwas = f"{S04_STD}/rmvp_mlm.{{trait}}.gwas.tsv",
            gff = config["input"]["ref_gff3"],
        output:
            intervals = f"{T_S06}/bpea/qtl.intervals.tsv",
            audit = f"{T_S06}/bpea/bpea_audit.json",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            bpea_bin = RT["bpea_bin"],
            p1 = config["bpea"]["p1"],
            outdir = f"{T_S06}/bpea",
        log:
            f"{LOG_DIR}/stage06/s06_bpea_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage06/s06_bpea_{{trait}}.tsv",
        threads: config["bpea"]["n_threads"]
        resources:
            mem_mb = 16000,
            runtime = 4320,
            cpus_per_task = config["bpea"]["n_threads"],
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            rm -f {params.outdir}/*intervals*.tsv
            {HOST_PY} {SCRIPTS}/stage06/prep_bpea_gwas.py {input.gwas} {params.outdir}/bpea_gwas.tsv > {log} 2>&1
            export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads}
            {params.bpea_bin} qtl --bfile {S01_OUT}/{PRE}.final_clean \
                --gwas {params.outdir}/bpea_gwas.tsv --p1 {params.p1} \
                --gff {input.gff} -p {params.outdir}/bpea -t {threads} >> {log} 2>&1 || true
            SRC=$(ls -t {params.outdir}/*intervals*.tsv 2>/dev/null | head -n1 || true)
            if [ -n "$SRC" ] && [ -s "$SRC" ]; then
                if [ "$(readlink -f "$SRC")" != "$(readlink -f {output.intervals})" ]; then
                    cp -f "$SRC" {output.intervals}.tmp && mv -f {output.intervals}.tmp {output.intervals}
                fi
            else
                printf "QTL\tCHR\tSTART\tEND\tNSNPS\tLEAD_SNP\tMIN_P\n" > {output.intervals}
            fi
            {HOST_PY} -c "import json, pathlib; p=pathlib.Path('{output.intervals}'); n=max(0, sum(1 for l in p.open() if l.strip())-1); pathlib.Path('{output.audit}').write_text(json.dumps({{'model':'bpea','n_intervals':n}}, indent=2)+'\n')"
            """


if M_SW.get("fast3_qei", False) and len(QEI_TRAITS) >= 2:
    rule s06_fast3_qei:
        input:
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
        output:
            hits = f"{OUT}/Stage06_QEI/qei_hits.tsv",
            audit = f"{OUT}/Stage06_QEI/qei_audit.json",
        params:
            qei_traits = ",".join(QEI_TRAITS),
            n_env = len(QEI_TRAITS),
            outdir = f"{OUT}/Stage06_QEI",
            env = RT["fast3_conda_env"],
            svpal = config["fast3"]["svpal"],
            svrad = config["fast3"]["svrad"],
            svmlod = config["fast3"]["svmlod"],
            seed = SEED,
        log:
            f"{LOG_DIR}/stage06/s06_fast3_qei.log",
        benchmark:
            f"{BENCH_DIR}/stage06/s06_fast3_qei.tsv",
        threads: config["fast3"]["n_threads"]
        resources:
            mem_mb = 64000,
            runtime = 1440,
            cpus_per_task = config["fast3"]["n_threads"],
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir}/raw $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage06/prep_fast3_qei.py {input.fam} {input.phe} "{params.qei_traits}" {params.outdir}/phe_qei.csv
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads}
            bash {SCRIPTS}/stage05/run_with_fast3_env.sh {SCRIPTS}/stage06/run_fast3_qei.R \
                {S01_OUT}/{PRE}.final_clean {params.outdir}/phe_qei.csv {params.outdir}/raw \
                {threads} {params.n_env} {params.svpal} {params.svrad} {params.svmlod} {params.seed} > {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage06/standardize_fast3_qei.py \
                --outdir {params.outdir}/raw --out-hits {output.hits} --out-audit {output.audit} >> {log} 2>&1
            """


if M_SW.get("remmax", True):
    rule s06_remmax:
        input:
            bed = f"{S01_OUT}/{PRE}.ldprune_30k.bed",
            bim = f"{S01_OUT}/{PRE}.ldprune_30k.bim",
            fam = f"{S01_OUT}/{PRE}.ldprune_30k.fam",
            phe = f"{S02_OUT}/traits.clean.tsv",
        output:
            epi = f"{T_S06}/remmax/epiAA_standardized.tsv",
            audit = f"{T_S06}/remmax/remmax_audit.json",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = f"{T_S06}/remmax",
            env = RT["remmax_conda_env"],
            p_cut = config["remmax"]["p_cut"],
            fdr_a = config["remmax"]["fdr_alpha"],
            exp_p = config["remmax"]["exploratory_p"],
            seed = SEED,
        log:
            f"{LOG_DIR}/stage06/s06_remmax_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage06/s06_remmax_{{trait}}.tsv",
        threads: config["remmax"]["n_threads"]
        resources:
            mem_mb = 48000,
            runtime=720,
            cpus_per_task = config["remmax"]["n_threads"],
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir}/raw $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage06/prep_remmax_pheno.py {input.fam} {input.phe} {wildcards.trait} {params.outdir}/pheno.txt
            set +u
            source {CONDA_SH}
            conda activate {params.env}
            set -u
            export OMP_NUM_THREADS={threads}
            ln -sf {input.bed} {params.outdir}/geno_30k.bed
            ln -sf {input.bim} {params.outdir}/geno_30k.bim
            ln -sf {input.fam} {params.outdir}/geno_30k.fam
            python {SCRIPTS}/stage06/run_remmax_epiAA.py \
                {params.outdir}/geno_30k {params.outdir}/pheno.txt {params.outdir}/raw/epiAA {params.p_cut} {params.seed} > {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage06/standardize_remmax.py \
                --raw-dir {params.outdir}/raw --bim-30k {input.bim} \
                --fdr-alpha {params.fdr_a} --exploratory-p {params.exp_p} \
                --out-tsv {output.epi} --out-audit {output.audit} >> {log} 2>&1
            """
