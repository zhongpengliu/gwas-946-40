#!/usr/bin/env bash
# Snakemake expects one state on stdout. An unqueryable job must not be
# reported as running indefinitely or as a confirmed failed computation.
set -euo pipefail
jobid="${1:-}"
jobid="${jobid%%;*}"
if [[ ! "$jobid" =~ ^[0-9]+$ ]]; then echo "Invalid Slurm job id" >&2; exit 1; fi
export PATH="/opt/gridview/slurm/bin:${PATH}"
for cmd in timeout squeue sacct; do
    command -v "$cmd" >/dev/null || { echo "Missing scheduler tool: $cmd" >&2; exit 1; }
done

# Accounting records can lag squeue briefly after a job leaves the queue.
for delay in 0 2 5 10; do
    if ((delay)); then sleep "$delay"; fi
    if out=$(timeout 15 squeue -h -j "$jobid" -o '%A' 2>/dev/null) && [[ "${out//[[:space:]]/}" == "$jobid" ]]; then
        echo running
        exit 0
    fi
    if states=$(timeout 15 sacct -j "$jobid" -n -X -P -o State 2>/dev/null); then
        state="${states%%[[:space:]|]*}"
        case "$state" in
            COMPLETED*) echo success; exit 0 ;;
            FAILED*|CANCELLED*|CANCELED*|TIMEOUT*|NODE_FAIL*|OUT_OF_ME*|PREEMPTED*|DEADLINE*|BOOT_FAIL*|REVOKED*) echo failed; exit 0 ;;
            RUNNING*|PENDING*|CONFIGURING*|COMPLETING*|SUSPENDED*|REQUEUED*|RESIZING*) echo running; exit 0 ;;
        esac
    fi
done
echo "Slurm status unavailable for job $jobid after four checks" >&2
exit 1
