#!/usr/bin/env bash
set -euo pipefail
MEM=${1:?mem_mb}
CPUS=${2:?cpus}
TIME=${3:?runtime_min}
RULE=${4:?rule}
JOBSCRIPT=${5:?jobscript}
mkdir -p log

case "$RULE" in
  s02_build_phenotypes|s04_lambda_qc|s05_fast3_qtn|s05_blink|s05_blupmrllm|s06_bpea|s06_remmax|s08_build_qtl_consensus|s09_susie_inf_finemap|s10_ricepilaf_score|s11_gene_prioritization|s12_backfill_and_manifest|s12_write_report|s12_all_traits_summary)
    EXCL="comput3"
    if (( TIME <= 240 )); then
      PART="Fast,Normal,fat,Low"
    elif (( TIME <= 720 )); then
      PART="Normal,fat,Low"
    else
      PART="Low,fat"
    fi
    ;;
  *)
    EXCL="comput3,comput9,comput10"
    if (( TIME <= 240 )); then
      PART="Fast,Normal,Low"
    elif (( TIME <= 720 )); then
      PART="Normal,Low"
    else
      PART="Low"
    fi
    ;;
esac

exec /opt/gridview/slurm/bin/sbatch --parsable \
  --partition="$PART" \
  --account=liuzhongpeng \
  --qos=user_liuzhongpeng_3171 \
  --exclude="$EXCL" \
  --cpus-per-task="$CPUS" \
  --mem="$MEM" \
  --time="$TIME" \
  --job-name="r946_${RULE}" \
  --output="log/slurm-%j-${RULE}.out" \
  --error="log/slurm-%j-${RULE}.err" \
  "$JOBSCRIPT"
