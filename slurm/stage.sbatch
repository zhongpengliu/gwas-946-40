#!/bin/bash
#SBATCH --job-name=rice_gwas
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out
set -euo pipefail
# 从仓库根目录提交，例如：
#   sbatch slurm/stage.sbatch height 02
# 多性状长阶段（02/04/05/06）建议按队列覆盖主控时限，例如：
#   sbatch --time=2-00:00:00 slurm/stage.sbatch height 04
# 部分失败续跑加 --resume：
#   sbatch --time=2-00:00:00 slurm/stage.sbatch height 04 --resume
if [ -n "${SLURM_JOB_ID:-}" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
  cd "$SLURM_SUBMIT_DIR"
fi

# 自动解析解释器：优先 GWAS_PYTHON -> 当前批次冻结的 runtime.host_python -> PATH python3
PY=""
if [ -n "${GWAS_PYTHON:-}" ] && [ -x "${GWAS_PYTHON}" ]; then
  PY="$GWAS_PYTHON"
elif [ $# -ge 1 ] && [ -f "runs/$1/config/config.yaml" ]; then
  cand=$(awk '
    /^runtime:[[:space:]]*$/ { in_rt=1; next }
    /^[^[:space:]]/ { in_rt=0 }
    in_rt && /^[[:space:]]+host_python:[[:space:]]*/ {
      sub(/^[[:space:]]+host_python:[[:space:]]*/, "")
      gsub(/^[\x27"]|[\x27"]$/, "")
      print
      exit
    }
  ' "runs/$1/config/config.yaml")
  if [ -n "${cand:-}" ] && [ -x "$cand" ]; then
    PY="$cand"
  fi
fi
if [ -n "$PY" ]; then
  case "$PY" in
    */*) export PATH="$(dirname "$PY"):${PATH:-}" ;;
  esac
else
  PY="python3"
fi
exec "$PY" gwas.py step "$@"
