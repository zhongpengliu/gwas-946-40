#!/usr/bin/env bash
#SBATCH --job-name=r946_stage13
#SBATCH --partition=Fast,Normal
#SBATCH --account=liuzhongpeng
#SBATCH --qos=user_liuzhongpeng_3171
#SBATCH --exclude=comput3
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=log/stage13-%j.out
#SBATCH --error=log/stage13-%j.err

set -euo pipefail
cd /public/home/liuzhongpeng/population_snp/rice_gwas_946
mkdir -p log
TAG="${1:-no_bpea}"
PY="/public/home/liuzhongpeng/miniconda3/envs/HiTE/bin/python"

# Require the matching robustness audit before rendering publication outputs.
test -s "output/ALL40_Tier_Robustness.${TAG}.tsv" || {
    echo "Missing Tier audit for ${TAG}. Run Snakemake all for this tag first." >&2
    exit 1
}

echo "[Stage13] Starting Publication Synthesis for tag=${TAG} on $(hostname) at $(date)"

# Step 0: Refresh Downstream Integration (safe & fast, ensures with_bpea also works in 1 click)
"$PY" workflow/scripts/downstream/integrate_known_genes_and_candidates.py   --pipeline-dir /public/home/liuzhongpeng/population_snp/rice_gwas_946   --known-xlsx "/public/home/liuzhongpeng/population_snp/rice_gwas_946/known gene lists-(geneID).xlsx"   --trait-meta /public/home/liuzhongpeng/population_snp/rice_gwas_946/resources/known_genes/traits_40_chinese_meta.csv   --downstream-tag "${TAG}"

# Step 1: Modules 1, 2, 5 (40 Annotated Manhattans, Top12 Grid, Phenome Landscape, Shared-region directions)
"$PY" workflow/scripts/stage13/s13_part1_manhattan_and_pleiotropy.py   --pipeline-dir /public/home/liuzhongpeng/population_snp/rice_gwas_946   --downstream-tag "${TAG}"   --threads 16

# Step 2: Modules 3, 4 (LocusZoom 3-Panel DeepDives, Ind/Jap Fst, Elite Pyramiding & Top20 Parents)
"$PY" workflow/scripts/stage13/s13_part2_locus_deepdive_and_pyramiding.py   --pipeline-dir /public/home/liuzhongpeng/population_snp/rice_gwas_946   --downstream-tag "${TAG}"   --plink-bin "/public/home/liuzhongpeng/software/plink_1.9/plink"

# Step 3: Modules 5 archive & 6 (Paper-ready Supp Tables S1-S6 Excel, CN/EN Methods, Delivery Index)
"$PY" workflow/scripts/stage13/s13_part3_tables_and_methods.py   --pipeline-dir /public/home/liuzhongpeng/population_snp/rice_gwas_946   --downstream-tag "${TAG}"

echo "[Stage13] ALL 6 MODULES COMPLETED SUCCESSFULLY at $(date)"
