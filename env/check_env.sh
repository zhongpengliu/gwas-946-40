#!/usr/bin/env bash
# ============================================================================
# Stage 00: Read-Only Pre-Flight Gate & Version Provenance Capture
# Usage: bash env/check_env.sh config/config.yaml [--out-json path.json]
# ============================================================================
set -euo pipefail

CFG="${1:-config/config.yaml}"
OUT_JSON=""
if [ "${2:-}" = "--out-json" ] && [ -n "${3:-}" ]; then
  OUT_JSON="$3"
fi

HOST_PY="/public/home/liuzhongpeng/miniconda3/bin/python3"
if [ ! -x "$HOST_PY" ]; then
  echo "[FAIL] Missing host python3: $HOST_PY" >&2
  exit 1
fi

"$HOST_PY" - "$CFG" "$OUT_JSON" << 'PY'
import json
import os
import subprocess
import sys
import time
from pathlib import Path
import yaml

cfg_path = Path(sys.argv[1]).resolve()
out_json = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 and sys.argv[2] else None
cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))

errors = []
checks = []
versions = {"checked_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "config": str(cfg_path), "inputs": {}, "host_tools": {}, "container_tools": {}, "conda_envs": {}}

def record(group, name, ok, detail):
    tag = "[OK]" if ok else "[FAIL]"
    print(f"{tag:7s} {group}.{name}: {detail}")
    checks.append((group, name, ok, detail))
    if not ok:
        errors.append(f"{group}.{name}: {detail}")

def run_cmd(cmd, allow_nonzero=False):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0 and not allow_nonzero:
        return False, p.stdout.strip()
    return True, p.stdout.strip()

# 1. Raw inputs
inp = cfg.get("input", {})
for k, v in inp.items():
    p = Path(v)
    ok = p.is_file() and p.stat().st_size > 0
    record("input", k, ok, f"{v} (size={p.stat().st_size if p.exists() else 0})")
    versions["inputs"][k] = {"path": v, "exists": ok, "size": p.stat().st_size if p.exists() else 0}
if "vcf" in inp:
    tbi = Path(inp["vcf"] + ".tbi")
    ok = tbi.is_file() and tbi.stat().st_size > 0
    record("input", "vcf_tbi", ok, str(tbi))

# 2. Runtime binaries & repos
rt = cfg.get("runtime", {})
for k in ("sif", "snakemake_bin", "host_python", "host_plink", "host_rscript", "blink_rscript", "conda_sh", "bpea_bin", "ricepilaf_dir"):
    p = Path(rt[k])
    ok = p.exists()
    record("runtime", k, ok, str(p))
susie_py = Path(rt["susie_inf_dir"]) / "susieinf" / "susieinf.py"
record("runtime", "susieinf_py", susie_py.is_file(), str(susie_py))
rlibs_dir = Path(rt["r_libs_dir"])
record("runtime", "r_libs_dir", rlibs_dir.is_dir(), str(rlibs_dir))

# 3. Host tool execution checks
for label, cmd in [
    ("snakemake", [rt["snakemake_bin"], "--version"]),
    ("host_python", [rt["host_python"], "--version"]),
    ("host_statistics", [rt["host_python"], "-c", "import numpy, scipy.stats, yaml; print(numpy.__version__, scipy.__version__)"]),
    ("host_plink", [rt["host_plink"], "--version"]),
    ("bpea", [rt["bpea_bin"], "--version"]),
]:
    ok, out = run_cmd(cmd, allow_nonzero=(label == "bpea"))
    line = out.splitlines()[0] if out else ""
    record("host", label, ok and bool(line), line)
    versions["host_tools"][label] = line

# 4. Singularity container checks
sif = rt["sif"]
bind = rt["singularity_bind"]
sing_prefix = ["singularity", "exec", "-B", bind, sif]
for tool, cmd in [
    ("bcftools", sing_prefix + ["bcftools", "--version"]),
    ("plink", sing_prefix + ["plink", "--version"]),
    ("admixture", sing_prefix + ["admixture", "--version"]),
    ("gemma", sing_prefix + ["gemma", "-h"]),
    ("emmax", sing_prefix + ["emmax-intel64"]),
    ("emmax_kin", sing_prefix + ["emmax-kin-intel64"]),
    ("magma", sing_prefix + ["magma", "--version"]),
    ("PopLDdecay", sing_prefix + ["PopLDdecay"]),
    ("LDBlockShow", sing_prefix + ["LDBlockShow"]),
    ("snpEff", sing_prefix + ["java", "-jar", "/opt/snpEff/snpEff.jar", "-version"]),
    ("R_container", sing_prefix + ["Rscript", "-e", 'pkgs=c("rMVP","lme4","emmeans","data.table","ggplot2","CMplot","pophelper","car","RColorBrewer","scatterplot3d","gridExtra"); ok=all(sapply(pkgs, requireNamespace, quietly=TRUE)); cat("R=", R.version.string, "PKGS_OK=", ok, "\n"); quit(status=ifelse(ok,0,1))']),
]:
    allow_nz = tool in ("gcta", "admixture", "gemma", "emmax", "emmax_kin", "PopLDdecay", "LDBlockShow")
    ok, out = run_cmd(cmd, allow_nonzero=allow_nz)
    first = " | ".join(l.strip() for l in out.splitlines()[:2] if l.strip()) if out else ""
    has_ok = bool(first) if tool != "R_container" else ("PKGS_OK= TRUE" in out)
    record("container", tool, has_ok and (ok or allow_nz), first[:160])
    versions["container_tools"][tool] = first[:160]

# 5. Conda environments & R/Python imports
conda_sh = rt["conda_sh"]
env_checks = [
    ("blink_gapit", f'{rt["blink_rscript"]} -e \'.libPaths(c("{rt["r_libs_dir"]}", .libPaths())); ok=requireNamespace("GAPIT", quietly=TRUE) && requireNamespace("BEDMatrix", quietly=TRUE); cat("GAPIT_OK=", ok, "\n"); quit(status=ifelse(ok,0,1))\''),
    ("Fast3VmrMLM", f'source "{conda_sh}" && conda activate {rt["fast3_conda_env"]} && export LD_LIBRARY_PATH="${{CONDA_PREFIX}}/lib/R/lib:${{CONDA_PREFIX}}/lib:${{LD_LIBRARY_PATH:-}}" && export LD_PRELOAD="${{CONDA_PREFIX}}/lib/libtbb.so.2" && Rscript -e \'library(Fast3VmrMLM); library(mrMLM); library(gaston); library(abess); cat("FAST3_MRMLM_OK=TRUE\n")\''),
    ("remmax_gmat", f'source "{conda_sh}" && conda activate {rt["remmax_conda_env"]} && python -c "import gmat, numpy; print(\x27GMAT_OK=\x27, numpy.__version__)"'),
    ("ricepilaf", f'source "{conda_sh}" && conda activate {rt["ricepilaf_conda_env"]} && python -c "import pandas; print(\x27RICEPILAF_PY_OK=\x27, pandas.__version__)"'),
    ("HiTE_plotting", '/public/home/liuzhongpeng/miniconda3/envs/HiTE/bin/python -c "import matplotlib, openpyxl, scipy, yaml, pandas; print(\x27HITE_PLOT_OK=\x27, matplotlib.__version__)"'),
]
for ename, sh_cmd in env_checks:
    ok, out = run_cmd(["bash", "-c", sh_cmd])
    line = [l for l in out.splitlines() if "OK=" in l or "OK" in l]
    msg = line[-1] if line else (out.splitlines()[-1] if out else "")
    record("conda", ename, ok, msg[:140])
    versions["conda_envs"][ename] = {"ok": ok, "detail": msg[:140]}

if out_json is not None:
    out_json.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_json.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(versions, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(out_json)
    print(f"[INFO] Wrote version provenance -> {out_json}")

if errors:
    print(f"\n[Stage 00 FAIL] {len(errors)} check(s) failed.", file=sys.stderr)
    sys.exit(1)
print(f"\n[Stage 00 PASS] All {len(checks)} checks passed cleanly.")
PY
