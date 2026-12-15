#!/usr/bin/env bash
# ============================================================================
# Stage 00: Layered Idempotent Deployment Script (env/install_all.sh)
# Usage: bash env/install_all.sh [--force]
# ============================================================================
set -euo pipefail

FORCE=0
if [ "${1:-}" = "--force" ]; then
  FORCE=1
fi

CONDA_SH="/public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh"
SIF="/public/home/liuzhongpeng/population_snp/genek_gwas_20240328/sif/GWAS_genek2024.sif"
BPEA_DIR="/public/home/liuzhongpeng/software/BPEA-0.1.0-linux-x86_64"
PLINK_BIN="/public/home/liuzhongpeng/software/plink_1.9/plink"
RICEPILAF_DIR="/public/home/liuzhongpeng/software/rice-pilaf/rice-pilaf"
SUSIE_DIR="/public/home/liuzhongpeng/population_snp/analysis_gaws_workflow_geno025/tools/fine-mapping-inf"

echo "=== [Layer 1] Container Check ==="
if [ ! -s "$SIF" ]; then
  echo "ERROR: Required Singularity image missing: $SIF" >&2
  exit 1
fi
echo "[OK] Singularity image present: $SIF"

echo "=== [Layer 2] Conda Environments (idempotent) ==="
source "$CONDA_SH"
env_exists() { conda env list | awk '{print $1}' | grep -qx "$1"; }

if [ "$FORCE" -eq 1 ] || ! env_exists "braker4_env"; then
  echo "[INFO] Create snakemake >=8.18 environment manually or via mamba create -n braker4_env -c bioconda snakemake=8.18.2"
else
  echo "[SKIP] Conda env braker4_env already exists"
fi

for env_name in Fast3VmrMLM remmax_gmat ricepilaf gwas_analysis; do
  if [ "$FORCE" -eq 1 ] || ! env_exists "$env_name"; then
    echo "[INFO] Conda env '$env_name' missing or --force set. Please provision via mamba/conda before Stage 05/06/10."
  else
    echo "[SKIP] Conda env '$env_name' already exists"
  fi
done

echo "=== [Layer 3] External Binaries & Source Repos ==="
for path in "$PLINK_BIN" "$BPEA_DIR/bpea" "$RICEPILAF_DIR" "$SUSIE_DIR/susieinf/susieinf.py"; do
  if [ -e "$path" ] && [ "$FORCE" -eq 0 ]; then
    echo "[SKIP] Present: $path"
  else
    echo "[WARN] Missing or rebuild requested: $path"
  fi
done

echo "[Stage 00] install_all.sh finished. Run 'bash env/check_env.sh config/config.yaml' to verify."
