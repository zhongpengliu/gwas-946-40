# ============================================================================
# Stage 07: Genome-Wide Gene-Level MAGMA Scoring
# Shared annotation (once) + per-{trait} gene scoring
# ============================================================================

from workflow.models import MAGMA_MIN_N

if M_SW.get("magma", True):
    rule s07_magma_annotate_shared:
        input:
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            gff3 = config["input"]["ref_gff3"],
            cmap = config["input"]["chrom_map"],
        output:
            gene_loc = f"{S07_SHARED}/gene.loc",
            snp_loc = f"{S07_SHARED}/snp.loc",
            annot = f"{S07_SHARED}/magma_ann.genes.annot",
        params:
            up_kb = int(config["gene_prioritization"]["gene_up_bp"]) // 1000,
            down_kb = int(config["gene_prioritization"]["gene_down_bp"]) // 1000,
        log:
            f"{LOG_DIR}/stage07/shared/magma_annotation.log",
        benchmark:
            f"{BENCH_DIR}/stage07/shared/magma_annotation.tsv",
        threads: 2
        resources:
            mem_mb = 8000,
            runtime = 60,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {S07_SHARED} $(dirname {log})
            {HOST_PY} {SCRIPTS}/stage07/parse_gff3_for_magma.py --gff3 {input.gff3:q} --chrom-map {input.cmap:q} --out {output.gene_loc} > {log} 2>&1
            awk '{{print $2"\t"$1"\t"$4}}' {input.bim} > {output.snp_loc}
            {SING} magma --annotate nonhuman window={params.up_kb},{params.down_kb} \
                --snp-loc {output.snp_loc} --gene-loc {output.gene_loc} \
                --out {S07_SHARED}/magma_ann >> {log} 2>&1
            """


    rule s07_magma_genomewide:
        input:
            impl = f"{SCRIPTS}/stage07/score_genes.py",
            fdr = f"{SCRIPTS}/stage07/add_magma_fdr.py",
            bed = f"{S01_OUT}/{PRE}.final_clean.bed",
            bim = f"{S01_OUT}/{PRE}.final_clean.bim",
            fam = f"{S01_OUT}/{PRE}.final_clean.fam",
            annot = f"{S07_SHARED}/magma_ann.genes.annot",
            gwas = f"{S04_STD}/{MAGMA_SOURCE_MODEL}.{{trait}}.gwas.tsv",
            trait_file = f"{S02_OUT}/traits_by_name/trait.{{trait}}.txt",
        output:
            genes_out = f"{T_S07}/magma.{{trait}}.genes.out",
            fdr_tsv = f"{T_S07}/magma.{{trait}}.genes.fdr.tsv",
        wildcard_constraints:
            trait = TRAIT_REGEX,
        params:
            outdir = T_S07,
            mode = config["magma"]["mode"],
            min_n = MAGMA_MIN_N,
        log:
            f"{LOG_DIR}/stage07/s07_magma_{{trait}}.log",
        benchmark:
            f"{BENCH_DIR}/stage07/s07_magma_{{trait}}.tsv",
        threads: 12 if config["magma"]["mode"] == "chromosome" else 1
        resources:
            mem_mb = 8000,
            runtime=480,
        shell:
            r"""
            set -euo pipefail
            mkdir -p {params.outdir} $(dirname {log})
            # Never substitute the whole panel when a phenotype is missing or underpowered.
            N_SAMP=$(awk '
                NR==FNR {{ if (seen[$2]++) exit 1; n++; next }}
                NF!=2 || !($1 in seen) || used[$1]++ {{exit 1}}
                {{rows++}}
                $2 !~ /^(NA|NaN|nan)$/ {{
                    if ($2 !~ /^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$/) exit 1
                    valid++
                }}
                END {{if (n != rows || valid < {params.min_n}) exit 1; print valid}}
            ' "{input.fam}" "{input.trait_file}") || {{
                echo "Invalid panel or fewer than {params.min_n} valid MAGMA observations for {wildcards.trait}" >&2
                exit 1
            }}
            awk 'BEGIN{{OFS="\t"; print "SNP","P"}} NR>1 && $8!="NA" {{print $1, $8}}' {input.gwas} > {params.outdir}/magma_pval.tsv
            export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
            {HOST_PY} {input.impl:q} --bfile {S01_OUT}/{PRE}.final_clean \
                --gene-annot {input.annot:q} --pval {params.outdir}/magma_pval.tsv --n "$N_SAMP" \
                --mode {params.mode} --workers {threads} --out {params.outdir}/magma.{wildcards.trait} \
                --command {SING} magma > {log:q} 2>&1
            {HOST_PY} {input.fdr:q} --genes-out {output.genes_out:q} --out-tsv {output.fdr_tsv:q} >> {log:q} 2>&1
            """
