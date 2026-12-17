import json
import os
import re

PROJ = config["project_dir"]
OUT = config["output_dir"]
SUMMARY = "AllTraits" if "step" in config else "ALL40"
LOG_DIR = config.get("log_dir", f"{PROJ}/log")
BENCH_DIR = config.get("benchmark_dir", f"{PROJ}/benchmarks")
TMPDIR = config["tmpdir"]
PRE = config["prefix"]
SEED = int(config.get("random_seed", 2026))
SCRIPTS = f"{PROJ}/workflow/scripts"

RT = config["runtime"]
SIF = RT["sif"]
BIND = RT["singularity_bind"]
SING = f"singularity exec -B {BIND} {SIF}"
HOST_PY = RT["host_python"]
HOST_PLINK = RT["host_plink"]
HOST_RSCRIPT = RT["host_rscript"]
BLINK_RSCRIPT = RT["blink_rscript"]
CONDA_SH = RT["conda_sh"]
R_LIBS_DIR = RT.get("r_libs_dir", "")

# Shared Stage output directories (Stages 01-04 + shared MAGMA/SnpEff bases)
PANEL = config.get("panel_dir", OUT)
S01_OUT = f"{PANEL}/Stage01_GenotypeQC"
S02_OUT = f"{OUT}/Stage02_Phenotype"
S03_OUT = f"{PANEL}/Stage03_StructureLD"
S04_OUT = f"{OUT}/Stage04_SingleLocus_LMM"
S04_STD = f"{S04_OUT}/std"
S07_SHARED = f"{OUT}/Stage07_MAGMA_Shared"
S10_SNPEFF_DB = f"{OUT}/Stage10_SnpEff_DB"

# Enabled model switches & dual-version downstream isolation (no_bpea vs with_bpea)
M_SW = config.get("models", {})
_cli_bpea = config.get("use_bpea", None)
if _cli_bpea is not None:
    if str(_cli_bpea).lower() not in ("true", "1", "yes", "false", "0", "no"):
        raise ValueError("Invalid use_bpea value")
    USE_BPEA = str(_cli_bpea).strip().lower() in ("true", "1", "yes")
else:
    USE_BPEA = bool(M_SW.get("bpea", False))

_raw_tag = str(config.get("downstream_tag", "auto")).strip()
DOWNSTREAM_TAG = ("with_bpea" if USE_BPEA else "no_bpea") if _raw_tag in ("", "auto") else _raw_tag

if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", DOWNSTREAM_TAG):
    raise ValueError("Invalid downstream_tag")
_wrong_mode = "no_bpea" if USE_BPEA else "with_bpea"
if re.search(rf"(^|[_.-]){_wrong_mode}($|[_.-])", DOWNSTREAM_TAG, re.I):
    raise ValueError("downstream_tag conflicts with use_bpea")

# Per-trait output directories (Stages 05-07 shared; Stages 08-12 isolated by DOWNSTREAM_TAG)
T_BASE = f"{OUT}/traits/{{trait}}"
T_S05 = f"{T_BASE}/Stage05_MultiLocus_GWAS"
T_S06 = f"{T_BASE}/Stage06_Haplotype_Interaction"
T_S07 = f"{T_BASE}/Stage07_MAGMA"
T_DOWN = f"{T_BASE}/{DOWNSTREAM_TAG}"
T_S08 = f"{T_DOWN}/Stage08_Consensus"
T_S09 = f"{T_DOWN}/Stage09_FineMapping_Audit"
T_S10 = f"{T_DOWN}/Stage10_Functional_MultiOmics"
T_S11 = f"{T_DOWN}/Stage11_Gene_Haplotype_Valid"
T_S12 = f"{T_DOWN}/Stage12_Final_Delivery"

# Traits & scopes
TCFG = config["traits"]
PRIMARY_TRAIT = TCFG["primary_trait"]
GWAS_TRAITS = list(TCFG["gwas_traits"])
QEI_TRAITS = list(TCFG.get("qei_traits", []))
QEI_TARGET_TRAIT = TCFG.get("qei_target_trait") if M_SW.get("fast3_qei", False) else None
if M_SW.get("fast3_qei", False):
    if len(QEI_TRAITS) < 2 or len(set(QEI_TRAITS)) != len(QEI_TRAITS) or QEI_TARGET_TRAIT not in GWAS_TRAITS:
        raise ValueError("QEI requires distinct environment columns and a configured GWAS qei_target_trait")
ALL_EXPORT_TRAITS = list(dict.fromkeys(GWAS_TRAITS + (QEI_TRAITS if QEI_TARGET_TRAIT else [])))
if not GWAS_TRAITS or len(set(GWAS_TRAITS)) != len(GWAS_TRAITS) or any(
    not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", t) for t in ALL_EXPORT_TRAITS
):
    raise ValueError("Expected unique, nonempty GWAS trait names and safe column names")
TRAIT_REGEX = "|".join(re.escape(t) for t in GWAS_TRAITS)

# Structure parameters
K_LIST = [int(k) for k in config["structure"]["admixture_k_list"]]

# Enabled model lists
CAMP_A_ENABLED = []
if M_SW.get("rmvp_mlm", True):
    CAMP_A_ENABLED.append("rmvp_mlm")
if M_SW.get("gemma_lmm", True):
    CAMP_A_ENABLED.append("gemma_lmm")
if M_SW.get("emmax", True):
    CAMP_A_ENABLED.append("emmax")
if M_SW.get("emmax_cov", True):
    CAMP_A_ENABLED.append("emmax_cov")

CAMP_B_ENABLED = []
for m in ("rmvp_farmcpu", "fast3_qtn", "blink", "blupmrllm"):
    if M_SW.get(m, True):
        CAMP_B_ENABLED.append(m)

SUSIE_SOURCE_MODEL = config.get("finemapping", {}).get("susie_source_model", "gemma_lmm")
if SUSIE_SOURCE_MODEL not in CAMP_A_ENABLED and CAMP_A_ENABLED:
    SUSIE_SOURCE_MODEL = CAMP_A_ENABLED[0]
