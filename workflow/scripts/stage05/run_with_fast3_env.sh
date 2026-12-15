#!/usr/bin/env bash
set -euo pipefail
if [ -z "${CONDA_PREFIX:-}" ]; then
  echo "run_with_fast3_env.sh: CONDA_PREFIX empty; activate Fast3VmrMLM first" >&2
  exit 1
fi
TBB2="${CONDA_PREFIX}/lib/libtbb.so.2"
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib/R/lib:${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
if [ -e "$TBB2" ]; then
  export LD_PRELOAD="${TBB2}${LD_PRELOAD:+:$LD_PRELOAD}"
fi
exec "${CONDA_PREFIX}/bin/Rscript" "$@"
