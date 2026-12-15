#!/usr/bin/env bash
# ==============================================================================
# Yazhou 服务器一键运行自定义 GWAS 绘图流程包装脚本
# 自动申请计算节点资源（不挤占登录节点 admin1），支持无参读取 plot_config.yaml 或任意命令行覆盖参数！
# ==============================================================================
set -euo pipefail
export PATH="/opt/gridview/slurm/bin:$PATH"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="/public/home/liuzhongpeng/miniconda3/envs/HiTE/bin/python"
CPUS="${PLOT_CPUS:-8}"
MEM="${PLOT_MEM:-24G}"
PARTITION="${PLOT_PARTITION:-Fast,Normal,Low}"

# 如果仅查询 40 性状列表 (--list-traits) 或 --help，直接在当前节点秒回，无需排队申请计算节点
for arg in "$@"; do
  if [[ "$arg" == "--list-traits" || "$arg" == "--help" || "$arg" == "-h" ]]; then
    exec "$PYTHON_BIN" "$SCRIPT_DIR/run_plots.py" "$@"
  fi
done

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  echo "[run_on_slurm] Detected active Slurm job ($SLURM_JOB_ID), running directly..."
  exec "$PYTHON_BIN" "$SCRIPT_DIR/run_plots.py" --threads "$CPUS" "$@"
else
  echo "[run_on_slurm] Requesting Slurm compute slot (partition=$PARTITION, cpus=$CPUS, mem=$MEM)..."
  exec srun --partition="$PARTITION" \
            --cpus-per-task="$CPUS" \
            --mem="$MEM" \
            --time=00:40:00 \
            --job-name=r946_plot \
            "$PYTHON_BIN" "$SCRIPT_DIR/run_plots.py" --threads "$CPUS" "$@"
fi
