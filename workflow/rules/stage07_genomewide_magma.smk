# ============================================================================
# Stage 07: Genome-Wide Gene-Level MAGMA Scoring
# Shared annotation (once) + per-{trait} gene scoring
# ============================================================================

if M_SW.get("magma", True):
    rule s07_magma_annotate_shared:
        input:
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            gff3 = config["input"]["ref_gff3"],
        output:
            gene_loc = f"{S07_SHARED}/gene.loc",
            snp_loc = f"{S07_SHARED}/snp.loc",
            annot = f"{S07_SHARED}/magma_ann.genes.annot",
        params:
            up_kb = int(config["gene_prioritization"]["gene_up_bp"]) // 1000,
            down_kb = int(config["gene_prioritization"]["gene_down_bp"]) // 1000,
        log:
            f"{LOG_DIR}/stage07/s07_magma_annotate_shared.log",
        benchmark:
            f"{BENCH_DIR}/stage07/s07_magma_annotate_shared.tsv",
        threads: 2
        resources:
            mem_mb = 8000,
            runtime = 60,
            cpus_per_task = 2,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {S07_SHARED} $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage07/parse_gff3_for_magma.py --gff3 {input.gff3} --out {output.gene_loc} > {log} 2>&1
            awk '{{print $2"\t"$1"\t"$4}}' {input.bim} > {output.snp_loc}
            {SING} magma --annotate nonhuman window={params.up_kb},{params.down_kb} \
                --snp-loc {output.snp_loc} --gene-loc {output.gene_loc} \
                --out {S07_SHARED}/magma_ann >> {log} 2>&1
            """


    rule s07_magma_genomewide:
        input:
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            annot = f"{S07_SHARED}/magma_ann.genes.annot",
            gwas = f"{S04_STD}/{SUSIE_SOURCE_MODEL}.{{trait}}.gwas.tsv",
            qc_json = f"{S01_OUT}/qc_metrics.json",
        output:
            genes_out = f"{T_S07}/magma.{{trait}}.genes.out",
            fdr_tsv = f"{T_S07}/magma.{{trait}}.genes.fdr.tsv",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = T_S07,
            trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        log:
            f"{LOG_DIR}/stage07/s07_magma_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage07/s07_magma_{{trait}}.tsv",
        threads: 2
        resources:
            mem_mb = 8000,
            runtime=480,
            cpus_per_task = 2,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            if [ -s "{params.trait_file}" ]; then
                N_SAMP=$(awk '$2 != "NA" && $2 != "NaN" && $2 != "nan" && $2 != "" {{n++}} END{{print n+0}}' "{params.trait_file}")
            else
                N_SAMP=0
            fi
            if [ "$N_SAMP" -lt 15 ]; then
                N_SAMP=$({HOST_PY} -c "import json; print(json.load(open('{input.qc_json}'))['n_samples'])")
            fi
            awk 'BEGIN{{OFS="\t"; print "SNP","P"}} NR>1 && $8!="NA" {{print $1, $8}}' {input.gwas} > {params.outdir}/magma_pval.tsv
            {SING} magma --bfile {S01_OUT}/{PRE}.final_clean \
                --gene-annot {input.annot} \
                --pval {params.outdir}/magma_pval.tsv N="$N_SAMP" \
                --out {params.outdir}/magma.{wildcards.trait} > {log} 2>&1
            {HOST_PY} {SCRIPTS}/stage07/add_magma_fdr.py --genes-out {output.genes_out} --out-tsv {output.fdr_tsv} >> {log} 2>&1
            """
