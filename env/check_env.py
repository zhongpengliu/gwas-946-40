#!/usr/bin/env python3
"""Stage 00. Validate this batch's configured inputs and tools before running analyses."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import random
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import yaml

parser = argparse.ArgumentParser()
parser.add_argument("config", nargs="?", default="config/config.yaml", type=Path)
parser.add_argument("--out-json", type=Path)
parser.add_argument("--workers", type=int, default=1)
parser.add_argument("--local", action="store_true", help="Single-node run; skip Slurm scheduler probe")
parser.add_argument("--check-slurm", action="store_true", help="Verify sbatch availability for cluster runs")
args = parser.parse_args()
if args.workers < 1:
    parser.error("workers must be positive")
cfg_path = args.config.resolve()
out_json = args.out_json
cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
models = cfg["models"]
use_bpea = models["bpea"]
errors = []
checks = []
versions = {
    "checked_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    "config": str(cfg_path),
    "config_sha256": hashlib.sha256(cfg_path.read_bytes()).hexdigest(),
    "slurm_controller": os.environ.get("SLURM_JOB_ID"),
    "use_bpea": use_bpea,
    "inputs": {}, "host_tools": {}, "container_tools": {}, "conda_envs": {},
}

def record(group, name, ok, detail):
    tag = "[OK]" if ok else "[FAIL]"
    print(f"{tag:7s} {group}.{name}: {detail}")
    checks.append((group, name, ok, detail))
    if not ok:
        errors.append(f"{group}.{name}: {detail}")

def run_cmd(cmd, help_tool=None):
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, errors="replace", timeout=180,
                           env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
    except (OSError, subprocess.TimeoutExpired) as exc:
        return False, str(exc)
    text = p.stdout.strip()
    if p.returncode == 0:
        return True, text
    # Some CLIs return a usage error even for version/help. Require a
    # recognizable tool banner and reject launch, loader and container errors.
    if (help_tool and p.returncode in (1, 2, 255)
            and help_tool.lower() in text.lower()
            and re.search(r"usage|version|options|--help", text, re.I)
            and not re.search(r"fatal:|not found|no such file|permission denied|shared libraries|traceback", text, re.I)):
        return True, text
    return False, f"exit {p.returncode}: {text}"


ok, head = run_cmd(["git", "-C", cfg["project_dir"], "rev-parse", "HEAD"])
versions["git_commit"] = head if ok else None
if ok:
    ok, dirty = run_cmd(["git", "-C", cfg["project_dir"], "status", "--porcelain", "--untracked-files=no"])
    versions["git_modified"] = bool(dirty) if ok else None

# 1. Effective inputs from gwas.py init
inp = cfg.get("input", {})
for k in ("traits_table", "chrom_map", "ref_fasta", "ref_gff3", "vcf", "keep_samples_list", "heritability_table", "trait_meta"):
    if k in ("heritability_table", "trait_meta") and not inp.get(k):
        continue
    if k in ("vcf", "keep_samples_list") and cfg.get("panel_dir"):
        continue
    v = inp.get(k, "")
    p = Path(v)
    ok = p.is_file() and p.stat().st_size > 0
    record("input", k, ok, f"{v} (size={p.stat().st_size if p.exists() else 0})")
    versions["inputs"][k] = {"path": v, "exists": ok, "size": p.stat().st_size if p.exists() else 0}
if "vcf" in inp:
    tbi = Path(inp["vcf"] + ".tbi")
    if Path(inp["vcf"] + ".csi").is_file():
        tbi = Path(inp["vcf"] + ".csi")
    ok = tbi.is_file() and tbi.stat().st_size > 0
    record("input", "vcf_index", ok, str(tbi))

# 2. Runtime binaries & repos
rt = cfg.get("runtime", {})
use_gapit = models["blink"] or models["mlmm"]
use_ricepilaf = models.get("ricepilaf", True)
for k in ("sif", "snakemake_bin", "host_python", "host_plink", "blink_rscript", "conda_sh", "bpea_bin", "ricepilaf_dir"):
    if (k == "bpea_bin" and not use_bpea) or (k == "blink_rscript" and not use_gapit) or (k == "ricepilaf_dir" and not use_ricepilaf):
        continue
    p = Path(rt.get(k, ''))
    ok = p.is_dir() if k == "ricepilaf_dir" else p.is_file() and p.stat().st_size > 0
    record("runtime", k, ok, str(p))
susie_py = Path(rt["susie_inf_dir"]) / "susieinf" / "susieinf.py"
record("runtime", "susieinf_py", susie_py.is_file(), str(susie_py))
if use_gapit:
    rlibs_dir = Path(rt["r_libs_dir"])
    record("runtime", "r_libs_dir", (rlibs_dir / "GAPIT/DESCRIPTION").is_file(), str(rlibs_dir))

# 3. Host tool execution checks
def independent_probes(commands):
    # Probe subprocesses concurrently. Emit records in a stable order in the controller.
    def probe(task):
        name, cmd, help_tool = task
        ok, text = run_cmd(cmd, help_tool)
        if name == "bpea" and not ok:
            ok, text = run_cmd([cmd[0], "--help"], "bpea")
        return name, ok, text

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        yield from pool.map(probe, commands)


host = [
    ("snakemake", [rt["snakemake_bin"], "--version"]),
    ("host_python", [rt["host_python"], "-c",
                     "import sys, yaml, numpy, scipy, pandas; "
                     "assert sys.version_info >= (3, 10), sys.version; "
                     "print('Python', sys.version.split()[0], 'OK')"]),
    ("plot_python", [rt.get("plot_python",rt["host_python"]), "-c",
                     "import sys, yaml, numpy, scipy, pandas, matplotlib, openpyxl, pysam, PIL; "
                     "print(sys.version.split()[0],numpy.__version__,scipy.__version__,pandas.__version__,"
                     "matplotlib.__version__,openpyxl.__version__,pysam.__version__,PIL.__version__)"]),
    ("host_statistics", [rt["host_python"], "-c", "import numpy, scipy.stats, pysam, yaml; print(numpy.__version__, scipy.__version__, pysam.__version__)"]),
    ("susie_inf", [rt["host_python"], "-B", "-c",
                   "import sys; sys.path.insert(0,sys.argv[1]); import susieinf; print(susieinf.__file__)",
                   str(susie_py.parent)]),
    ("host_plink", [rt["host_plink"], "--version"]),
    ("bpea", [rt.get("bpea_bin", ""), "--version"]),
]
if models["ldblockshow"]:
    host.append(("pdfinfo", ["pdfinfo", "-v"]))
    if not cfg.get("panel_dir"):
        host.append(("pillow", [rt["host_python"], "-c", "from PIL import Image; print(Image.__version__)"]))
slurm_cfg = cfg.get("slurm") or {}
if not args.local and (args.check_slurm or os.environ.get("SLURM_JOB_ID")) and (slurm_cfg.get("partition") or slurm_cfg.get("partitions")):
    host.append(("slurm_sbatch", ["sbatch", "--version"]))
host_jobs = [(label, cmd, "bpea" if label == "bpea" else None)
             for label, cmd in host if label != "bpea" or use_bpea]
for label, ok, out in independent_probes(host_jobs):
    line = out.splitlines()[0] if out else ""
    record("host", label, ok and bool(line), line)
    versions["host_tools"][label] = line

# A version banner does not exercise Snakemake's scheduler or job execution.
with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
    snakefile = Path(tmp) / "Snakefile"
    snakefile.write_text('rule probe:\n    output: "ready"\n    shell: "echo ready > {output}"\n')
    ok, log = run_cmd([rt["snakemake_bin"], "--directory", tmp, "--snakefile", str(snakefile),
                       "--cores", "1", "--scheduler", "greedy", "--executor", "local"])
    marker = Path(tmp) / "ready"
    ok = ok and marker.is_file() and marker.read_text().strip() == "ready"
    record("host", "snakemake_job", ok, "greedy local probe" if ok else log[-600:])

# 4. Singularity container checks
sif = rt["sif"]
bind = rt["singularity_bind"]
sing_prefix = [rt.get("container_engine","singularity"), "exec", "-B", bind, sif]
# 无参数调用会异常退出。用模拟数据实际检查亲缘矩阵和关联结果。
rng = random.Random(350)
if models["emmax"]:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
        prefix = folder + "/demo"
        with open(prefix+".tfam","w") as fam, open(prefix+".pheno","w") as ph:
            for i in range(32):
                print(i+1,i+1,0,0,1,-9,file=fam)
                print(i+1,i+1,rng.random(),file=ph)
        with open(prefix+".tped","w") as geno:
            for j in range(100):
                print(1,"rs"+str(j),0,j+1,*(rng.choice(["1 1","2 2"]) for _ in range(32)),file=geno)
        for name, command, suffix, rows in [
            ("emmax_kin", ["emmax-kin-intel64","-v","-d","10","-o",prefix+".kin",prefix], ".kin",32),
            ("emmax", ["emmax-intel64","-v","-d","10","-t",prefix,"-p",prefix+".pheno","-k",prefix+".kin","-o",prefix], ".ps",100)
        ]:
            ok, out = run_cmd(sing_prefix + command)
            result = Path(prefix+suffix)
            lines = result.read_text().splitlines() if result.is_file() else []
            try:
                ok = ok and len(lines)==rows and all(
                    len(row.split())==32 and all(math.isfinite(float(x)) for x in row.split())
                    if name=="emmax_kin" else 0 <= float(row.split()[-1]) <= 1 for row in lines)
                if name == "emmax" and cfg["finemapping"]["susie_source_model"] in ("emmax", "emmax_cov"):
                    ok = ok and all(len(row.split()) == 4 and 0 < float(row.split()[2]) < math.inf for row in lines)
            except (ValueError, IndexError):
                ok = False
            detail = f"synthetic test: {len(lines)}/{rows} rows"
            if not ok:
                detail += " " + out[:100] + " " + out[-300:]
            record("container", name, ok, detail)
            versions["container_tools"][name] = detail

packages = ["rMVP", "data.table", "ggplot2", "CMplot"]
if not cfg.get("panel_dir"):
    packages.extend(["pophelper", "RColorBrewer"])
r_check = (f'pkgs=c({",".join(map(json.dumps, packages))}); '
           'ok=all(sapply(pkgs, requireNamespace, quietly=TRUE)); '
           'cat("R=", R.version.string, "PKGS_OK=", ok); quit(status=ifelse(ok,0,1))')

container_jobs = []
for tool, cmd in [
    ("bcftools", sing_prefix + ["bcftools", "--version"]),
    ("plink", sing_prefix + ["plink", "--version"]),
    ("admixture", sing_prefix + ["admixture", "--version"]),
    ("gemma", sing_prefix + ["gemma", "-h"]),
    ("magma", sing_prefix + ["magma", "--version"]),
    ("PopLDdecay", sing_prefix + ["PopLDdecay"]),
    ("LDBlockShow", sing_prefix + ["LDBlockShow"]),
    ("snpEff", sing_prefix + ["java", "-jar", "/opt/snpEff/snpEff.jar", "-version"]),
    ("R_container", sing_prefix + ["Rscript", "-e", r_check]),
]:
    if tool == "LDBlockShow" and not models["ldblockshow"]:
        continue
    if cfg.get("panel_dir") and tool in ("admixture", "PopLDdecay"):
        continue
    help_tool = tool.split("_")[0] if tool in ("admixture", "gemma", "emmax", "emmax_kin", "PopLDdecay", "LDBlockShow") else None
    container_jobs.append((tool, cmd, help_tool))
for tool, ok, out in independent_probes(container_jobs):
    first = " | ".join(l.strip() for l in out.splitlines()[:2] if l.strip()) if out else ""
    has_ok = bool(first) if tool != "R_container" else ("PKGS_OK= TRUE" in out)
    record("container", tool, has_ok and ok, first[:160])
    versions["container_tools"][tool] = first[:160]

# 5. Construct commands only for tools enabled in this batch.
def conda_command(name, *args):
    return ["bash", "-c", 'source "$1" && conda activate "$2" && shift 2 && "$@"',
            "probe", rt["conda_sh"], rt[name], *args]


def record_environment(label, ok, out):
    lines = [line for line in out.splitlines() if "OK" in line]
    detail = lines[-1] if ok and lines else out[-450:]
    record("conda", label, ok, detail)
    versions["conda_envs"][label] = {"ok": ok, "detail": detail}


conda_jobs = []
if use_gapit:
    code = (f'.libPaths(c("{rt["r_libs_dir"]}",.libPaths())); library(GAPIT, lib.loc="{rt["r_libs_dir"]}"); '
            'library(BEDMatrix); library(data.table); stopifnot(as.character(packageVersion("GAPIT"))=="4.1.0"); ')
    if models["blink"]:
        code += 'stopifnot("Multi_iter" %in% names(formals(GAPIT))); '
    if models["mlmm"]:
        code += ('f <- get("mlmm_cof",asNamespace("GAPIT")); '
                 'stopifnot(identical(names(formals(f)),c("Y","X","cofs","K","nbchunks","maxsteps","thresh"))); ')
    code += 'cat("GAPIT_OK=",as.character(packageVersion("GAPIT")))'
    conda_jobs.append(("GAPIT", [rt["blink_rscript"], "--vanilla", "-e", code], None))

if models["fast3_qtn"]:
    wrapper = Path(cfg["project_dir"]) / "workflow/scripts/stage05/run_with_fast3_env.sh"
    conda_jobs.append(("Fast3VmrMLM", conda_command("fast3_conda_env", "bash", str(wrapper), "-e",
                'library(Fast3VmrMLM); stopifnot(as.character(packageVersion("Fast3VmrMLM"))=="3.0",'
                'all(c("fitNULLMLM_Fast3V_NCII","Fast3VmrMLM_Waldtest_NCII","Fast3VmrMLM_EbayesEM_NCII",'
                '"setgeno_preKin_NCII","closeGenoFile_plink_preKin_NCII","getn_elements_preKin_NCII",'
                '"getMACVec_preKin_NCII","VarianceRatio_preKin_NCII","getCoefficients_preKin_NCII",'
                '"getAIScore_q_preKin_NCII","fitglmmaiRPCG_q_preKin_NCII","getPy_preKin_NCII",'
                '"setPLINKobjInCPP_NCII","closegenofile_R_NCII","openOutfile_single_NCII",'
                '"mainMarkerInCPP_NCII","pSelect_cpp_NCII") %in% getNamespaceExports("Fast3VmrMLM")));'
                'cat("FAST3_OK=TRUE")'), None))

if models["blupmrllm"]:
    code = ('library(mrMLM); library(gaston); library(abess); library(BEDMatrix); library(data.table); '
            'library(bigmemory); stopifnot(all(c("Kbm","LMM_bm","ebayes_EM") %in% getNamespaceExports("mrMLM"))); '
            'cat("MRMLM_OK=", as.character(packageVersion("mrMLM")))')
    conda_jobs.append(("BLUPmrMLM", conda_command("fast3_conda_env", "Rscript", "-e", code), None))

if models["remmax"]:
    conda_jobs.append(("remmax_gmat", conda_command("remmax_conda_env", "python", "-c",
                "import gmat, numpy; print('GMAT_OK=', getattr(gmat, '__version__', 'unreported'), numpy.__version__)"), None))

for result in independent_probes(conda_jobs):
    record_environment(*result)

sys.path.insert(0, str(Path(cfg["project_dir"])))
from workflow.genome_meta import is_nipponbare_coordinate_system, raw_vcf_chromosomes, read_chrom_map
from workflow.scripts.stage10.prepare_reference import validate_reference
ref_lengths = {}
try:
    cmap = read_chrom_map(inp["chrom_map"])
    expected = {c: name for name, c in cmap.items()}
    native = {int(c): name for c, name in cfg.get("panel_contigs", {}).get("clean", expected).items()}
    ref_lengths = validate_reference(Path(inp["ref_fasta"]), Path(inp["ref_gff3"]), cmap, native)
    record("input", "reference_lengths", True, str(ref_lengths))
except (KeyError, OSError, ValueError) as error:
    record("input", "reference_lengths", False, str(error))

if "vcf" in inp and not cfg.get("panel_dir"):
    try:
        contigs = raw_vcf_chromosomes(inp["vcf"], read_chrom_map(inp["chrom_map"]))
        stage01 = read_chrom_map(inp.get("vcf_chrom_map", inp["chrom_map"]))
        expected = {int(c): name for c, name in cfg["panel_contigs"]["keep"].items()}
        ok = contigs == expected and list(stage01.items()) == [(expected[c], c) for c in sorted(expected)]
        record("input", "vcf_contigs", ok, f"VCF={contigs} Stage01={stage01}")
    except (ImportError, KeyError, OSError, ValueError) as error:
        record("input", "vcf_contigs", False, str(error))

if use_ricepilaf:
    nb_ok, nb_detail = is_nipponbare_coordinate_system(ref_lengths)
    record("input", "ricepilaf_coordinates", nb_ok,
           nb_detail if nb_ok else f"Non-Nipponbare coordinates ({nb_detail}); re-init with --no-ricepilaf")
    # Exercise Stage 10 on a small nonempty Nipponbare interval. The probe has its own cache.
    pilaf = cfg["ricepilaf"]
    app = Path(rt["ricepilaf_dir"])
    needed = ["callbacks/lift_over/util.py", "callbacks/summary/util.py", "callbacks/constants.py",
              "config/parse_config.py", "static/app_data/annotations/Nb", "static/app_data/network_modules"]
    missing = [name for name in needed if not (app / name).exists()]
    record("runtime", "ricepilaf_data", not missing, str(missing) if missing else str(app))
    if not missing:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
            windows = Path(folder) / "probe.tsv"
            windows.write_text("name\tQTL_ID\tchrom\tstart\tend\nprobe\tprobe\t1\t250000\t370000\n")
            script = Path(cfg["project_dir"]) / "workflow/scripts/stage10/run_ricepilaf_summary.py"
            probe = conda_command("ricepilaf_conda_env", "python", str(script), "--install-dir", str(app),
                                  "--windows-tsv", str(windows), "--network", pilaf["coexpression_network"],
                                  "--algorithm", pilaf["coexpression_algorithm"],
                                  "--module-size", str(pilaf["coexpression_module_size"]), "--top-n", "1",
                                  "--out-dir", str(Path(folder)/"probe_result"))
            record_environment("ricepilaf", *run_cmd(probe))
            genes = Path(folder) / "probe_result/ricepilaf_top_genes.tsv"
            scored = genes.is_file() and len(genes.read_text().splitlines()) == 2
            record("conda", "ricepilaf_score", scored, "Nipponbare probe scored" if scored else "No result for Nipponbare probe")

if out_json is not None:
    out_json.parent.mkdir(parents=True, exist_ok=True)
    versions["status"] = "FAIL" if errors else "PASS"
    versions["checks"] = [{"group": group, "tool": name, "ok": ok} for group, name, ok, _ in checks]
    with tempfile.NamedTemporaryFile("w", dir=out_json.parent, encoding="utf-8", delete=False) as tmp:
        json.dump(versions, tmp, indent=2, ensure_ascii=False)
        tmp.write("\n")
    Path(tmp.name).replace(out_json)
    print(f"[INFO] Wrote version provenance -> {out_json}")

if errors:
    print(f"\n[Stage 00 FAIL] {len(errors)} check(s) failed.", file=sys.stderr)
    sys.exit(1)
print(f"\n[Stage 00 PASS] All {len(checks)} checks passed cleanly.")
