#!/bin/bash
#SBATCH --job-name=rice_gwas
#SBATCH --partition=Normal,Low
#SBATCH --exclude=comput3,comput9,comput10
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out
set -euo pipefail
# 从仓库根目录提交，例如 sbatch slurm/stage.sbatch height 02
# 只运行指定阶段。查看 slurm-作业号.out 和 runs/批次名/log。
cd "$SLURM_SUBMIT_DIR"
export PATH="/opt/gridview/slurm/bin:$PATH"
exec "$HOME/miniconda3/bin/python3" gwas.py step "${1:?批次名}" "${2:?两位阶段号}"
