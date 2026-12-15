#!/usr/bin/env bash
# ==============================================================================
# 本地 Mac 一键从 Yazhou 拉取自定义绘图结果目录
# 用法：
#   bash /Users/liuzhongpeng/群体分析/plotting_pipeline/pull_plots_from_yazhou.sh <job_name>
# 若不传 <job_name>，会自动列出 Yazhou 服务器 output/Custom_Plots/ 下所有已生成的任务目录。
# ==============================================================================
set -euo pipefail

REMOTE_BASE="/public/home/liuzhongpeng/population_snp/rice_gwas_946/output/Custom_Plots"
LOCAL_BASE="/Users/liuzhongpeng/群体分析/Custom_Plots"

if [[ $# -lt 1 ]]; then
  echo "当前 Yazhou 服务器 ($REMOTE_BASE) 已有的绘图任务文件夹："
  ssh yazhou "ls -1dt $REMOTE_BASE/* 2>/dev/null | xargs -n1 basename" || echo "（暂无任务）"
  echo ""
  echo "拉取用法: bash $0 <job_name>"
  exit 0
fi

JOB_NAME="$1"
DEST="$LOCAL_BASE/$JOB_NAME"
mkdir -p "$DEST"

echo "[pull_plots] 正在从 Yazhou 同步 $REMOTE_BASE/$JOB_NAME -> $DEST ..."
ssh yazhou "tar -C '$REMOTE_BASE/$JOB_NAME' -czf - ." | tar -C "$DEST" -xzf -
echo "[pull_plots] 同步完成！本地路径: $DEST"
ls -lh "$DEST"
