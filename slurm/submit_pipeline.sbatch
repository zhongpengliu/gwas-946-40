#!/usr/bin/env bash
#SBATCH --job-name=rice_gwas_946_ctrl
#SBATCH --partition=Normal
#SBATCH --account=liuzhongpeng
#SBATCH --qos=user_liuzhongpeng_3171
#SBATCH --exclude=comput3,comput9,comput10
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=log/ctrl-%j.out
#SBATCH --error=log/ctrl-%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p log benchmarks
bootstrap="${GWAS_BOOTSTRAP_PYTHON:-/public/home/liuzhongpeng/miniconda3/bin/python3}"
if [ ! -x "$bootstrap" ]; then bootstrap=python3; fi
exec "$bootstrap" profiles/cluster_generic/launch.py default "$@"
