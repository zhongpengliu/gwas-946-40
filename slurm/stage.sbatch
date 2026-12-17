#!/bin/bash
#SBATCH --job-name=rice_gwas
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out
set -euo pipefail
# 从仓库根目录提交，例如 sbatch slurm/stage.sbatch height 02
# 只运行指定阶段。查看 slurm-作业号.out 和 runs/批次名/log。
cd "$SLURM_SUBMIT_DIR"
# 主控使用站点默认分区和内存。子作业读取本批配置。
export PATH="$HOME/miniconda3/bin:/opt/gridview/slurm/bin:$PATH"
exec python3 gwas.py step "$@"
