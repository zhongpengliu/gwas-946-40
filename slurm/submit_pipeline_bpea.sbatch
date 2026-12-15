#!/usr/bin/env bash
#SBATCH --job-name=r946_bpea_ctrl
#SBATCH --partition=Low
#SBATCH --account=liuzhongpeng
#SBATCH --qos=user_liuzhongpeng_3171
#SBATCH --exclude=comput3,comput9,comput10
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=10-00:00:00
#SBATCH --output=log/ctrl-bpea-%j.out
#SBATCH --error=log/ctrl-bpea-%j.err

set -euo pipefail
cd /public/home/liuzhongpeng/population_snp/rice_gwas_946
mkdir -p log output/Stage00_Env benchmarks

TARGET="${1:-all}"
EXTRA_ARGS="${2:-}"

echo "[Stage 00] Pre-flight check..."
bash env/check_env.sh config/config.yaml --out-json output/Stage00_Env/env_versions.json

SNAKEMAKE_BIN="/public/home/liuzhongpeng/miniconda3/envs/braker4_env/bin/snakemake"
echo "[Snakemake] Running with_bpea target=${TARGET} ${EXTRA_ARGS}"
exec "$SNAKEMAKE_BIN" \
  --profile profiles/cluster_generic \
  --configfile config/config.yaml \
  --config use_bpea=true \
  --rerun-incomplete \
  $EXTRA_ARGS \
  -- "$TARGET"
