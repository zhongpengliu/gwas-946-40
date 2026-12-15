#!/usr/bin/env bash
jobid="${1:-}"
export PATH="/opt/gridview/slurm/bin:${PATH}"
if [ -z "$jobid" ]; then
  echo failed
  exit 0
fi
out=$(timeout 15 squeue -j "$jobid" 2>/dev/null || true)
if echo "$out" | awk 'NR>1{found=1} END{exit !found}'; then
  echo running
  exit 0
fi
st=$(timeout 15 sacct -j "$jobid" -n -X -o State 2>/dev/null | head -1 | tr -d ' ' || true)
case "$st" in
  COMPLETED*) echo success ;;
  FAILED*|CANCELLED*|CANCELED*|TIMEOUT*|NODE_FAIL*|OUT_OF_MEMORY*|PREEMPTED*|DEADLINE*|BOOT_FAIL*) echo failed ;;
  RUNNING*|PENDING*|CONFIGURING*|COMPLETING*|SUSPENDED*|REQUEUED*|RESIZING*) echo running ;;
  "") echo running ;;
  *) echo failed ;;
esac
