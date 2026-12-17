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
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p log benchmarks
bootstrap="${GWAS_BOOTSTRAP_PYTHON:-/public/home/liuzhongpeng/miniconda3/bin/python3}"
if [ ! -x "$bootstrap" ]; then bootstrap=python3; fi
exec "$bootstrap" profiles/cluster_generic/launch.py bpea "$@"
