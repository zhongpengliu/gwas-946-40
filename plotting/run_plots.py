#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rice_gwas_946 Self-Service Modular GWAS Visualization & Locus Deep-Dive Engine (v2)
===================================================================================
Supports Mode C (YAML Config + CLI Overrides) on Yazhou HPC.
Generates up to 5 modular figure/table packs for ANY user-chosen traits & Tiers:
  1. phenotype     : Phenotypic distribution + Indica/Japonica + ADMIXTURE subpop boxplots
  2. manhattan     : Single-trait whole-genome Manhattan with distinct Tier 1 / 2 / 3 colors & markers,
                     trait-matched known genes, optional auto broken Y-axis (//), and pixel-exact
                     skyline + leader-line collision-free annotation layout
  3. grid          : Multi-trait combined Manhattan panel/grid with Tier 1 / 2 / 3 colors & markers
  4. model_compare : 4-LMM (GEMMA / rMVP / EMMAX+PCA / EMMAX) vertically aligned comparison Manhattan
  5. locus         : Regional LocusZoom (PLINK LD r2) + MSU7 exon-intron models + within-subpop validation + Excel
"""

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy import stats
import yaml

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.linewidth"] = 0.85

# MSU7 chromosome lengths (bp)
MSU7_LEN = {
    1: 43270923, 2: 35937250, 3: 36413819, 4: 35502694,
    5: 29958434, 6: 31248787, 7: 29697621, 8: 28443022,
    9: 23012720, 10: 23207287, 11: 29021106, 12: 27531856,
}
CHR_GAP = 4_000_000
CHR_OFFSET, CHR_CENTER = {}, {}
_cur = 0
for _c in range(1, 13):
    CHR_OFFSET[_c] = _cur
    CHR_CENTER[_c] = _cur + MSU7_LEN[_c] / 2.0
    _cur += MSU7_LEN[_c] + CHR_GAP
TOTAL_SPAN = _cur - CHR_GAP

# Clean English titles/units for all 40 traits (prevents CJK tofu boxes on Linux nodes)
TRAIT_EN_META = {
    "CSQ_field_all_BLUP": "Heading Date (17 Field Envs BLUP, days)",
    "CSQ_field_lowmidlat_BLUP": "Heading Date (14 Low/Mid-Lat Envs BLUP, days)",
    "CSQ_YD_YG_BLUP": "Heading Date (4 Photoperiod/Temp Envs BLUP, days)",
    "LC_BLUP": "Grain Length (12 Envs BLUP, mm)",
    "LK_BLUP": "Grain Width (12 Envs BLUP, mm)",
    "QLZ_BLUP": "1000-Grain Weight (12 Envs BLUP, g)",
    "CKB_BLUP": "Grain Length/Width Ratio (11 Envs BLUP)",
    "LH_BLUP": "Grain Thickness (2 Envs BLUP, mm)",
    "ZG_BLUP": "Plant Height (11 Envs BLUP, cm)",
    "SC_BLUP": "Panicle Length (12 Envs BLUP, cm)",
    "YXFN_BLUP": "Effective Tillers (9 Envs BLUP)",
    "YXSS_BLUP": "Effective Panicle Number (2 Envs BLUP)",
    "YCZG_BLUP": "Primary Panicle Branches (8 Envs BLUP)",
    "ECZG_BLUP": "Secondary Panicle Branches (8 Envs BLUP)",
    "SSLS_BLUP": "Filled Grains per Panicle (6 Envs BLUP)",
    "DSLS_BLUP": "Total Spikelets per Panicle (5 Envs BLUP)",
    "JYCD_BLUP": "Flag Leaf Length (6 Envs BLUP, cm)",
    "JYKD_BLUP": "Flag Leaf Width (6 Envs BLUP, cm)",
    "JYJD_BLUP": "Flag Leaf Angle (4 Envs BLUP, deg)",
    "HYCD_zBLUP": "Anther Length (4 Envs Z-BLUP)",
    "ZTCD_zBLUP": "Stigma Length (4 Envs Z-BLUP)",
    "MWB_BLUP": "Seedling Blast Score (10 Envs BLUP)",
    "ZFNS_2018_Nanning": "Total Tillers (2018 Nanning)",
    "NLspad_22LiaoNing": "Cold Tolerance SPAD (2022 Liaoning)",
    "NDL_22ZheJiang": "Low-P Tolerance Index (2022 Zhejiang)",
    "NDLfns_22ZheJiang": "Low-P Tiller Ratio (2022 Zhejiang)",
    "NDLcc_22ZheJiang": "Low-P Plot Yield (2022 Zhejiang)",
    "NLhltrl_24HaiNroom": "Cold Root Total Length trl (2024 Hainan)",
    "NLhlard_24HaiNroom": "Cold Root Avg Diameter ard (2024 Hainan, mm)",
    "NLhltrv_24HaiNroom": "Cold Root Volume trv (2024 Hainan)",
    "HNLhltrsa_24HaiNroom": "Cold Root Surface Area trsa (2024 Hainan)",
    "NLhltrpa_24HaiNroom": "Cold Root Projected Area trpa (2024 Hainan)",
    "NLhltrt_24HaiNroom": "Cold Root Tips trt (2024 Hainan)",
    "NLcl1_24HaiNroom": "Cold Tolerance Index cl1 (2024 Hainan)",
    "NLd_24HaiNroom": "Cold Tolerance Index d (2024 Hainan)",
    "P6_2018_Beijing": "Xoo Race P6 Lesion Length (2018 Beijing, cm)",
    "C5_2018_Beijing": "Xoo Race C5 Lesion Length (2018 Beijing, cm)",
    "T1_2018_Beijing": "Xoo Race T1 Lesion Length (2018 Beijing, cm)",
    "K85_2018_Beijing": "Xoo Race K85 Lesion Length (2018 Beijing, cm)",
    "NLfyl_22LiaoNing": "Cold Germination Rate (2022 Liaoning)",
}

# Mapping from 40-trait biological category (生物学分类) -> matching known gene trait tags
CATEGORY_TO_KNOWN_TAGS = {
    "抗白叶枯病": {"抗病性"},
    "抗病": {"抗病性"},
    "粒型与粒重": {"千粒重", "品质性状", "每穗粒数"},
    "穗部与分蘖": {"每穗粒数", "分蘖数", "育性"},
    "分蘖补充": {"分蘖数", "每穗粒数"},
    "株型与叶型": {"株高", "倒伏性", "分蘖数"},
    "抽穗期": {"每穗粒数", "株高", "育性", "千粒重"},
    "杂交稻花器": {"育性", "每穗粒数"},
    "室内耐冷根系": {"干旱性", "耐盐性", "耐涝性", "中胚轴长度"},
    "田间耐冷": {"干旱性", "耐盐性", "耐涝性"},
    "耐低磷": {"干旱性", "耐盐性", "分蘖数", "每穗粒数"},
}

MODEL_LABELS = {
    "gemma_lmm": "GEMMA Exact LMM",
    "rmvp_mlm": "rMVP MLM",
    "emmax_cov": "EMMAX (Kinship + PCA)",
    "emmax": "EMMAX (Kinship Only)",
}
MODEL_ALIASES = {
    "gemma": "gemma_lmm",
    "gemma_lmm": "gemma_lmm",
    "rmvp": "rmvp_mlm",
    "rmvp_mlm": "rmvp_mlm",
    "emmax_cov": "emmax_cov",
    "emmax": "emmax",
}

# Distinct Visual Styles for Tier 1 / Tier 2 / Tier 3 (Color + Marker Shape!)
TIER_STYLE = {
    "Tier 1": {
        "tower_color": "#D32F2F",   # Crimson Red SNP tower
        "peak_color": "#B71C1C",
        "box_bg": "#FFF5F5",
        "marker": "*",              # 5-Pointed Star
        "peak_size": 160,
        "tower_size": 9.8,
        "zorder": 9,
        "short": "T1",
        "legend": "Tier 1 Consensus (Red Star)",
    },
    "Tier 2": {
        "tower_color": "#F57C00",   # Vivid Amber-Orange SNP tower
        "peak_color": "#E65100",
        "box_bg": "#FFF8E1",
        "marker": "D",              # Diamond
        "peak_size": 66,
        "tower_size": 8.2,
        "zorder": 8,
        "short": "T2",
        "legend": "Tier 2 Multi-Model (Orange Diamond)",
    },
    "Tier 3": {
        "tower_color": "#00897B",   # Emerald Teal SNP tower
        "peak_color": "#00695C",
        "box_bg": "#E0F2F1",
        "marker": "^",              # Up-Triangle
        "peak_size": 50,
        "tower_size": 6.8,
        "zorder": 7,
        "short": "T3",
        "legend": "Tier 3 Exploratory PASS (Teal Triangle)",
    },
    "Tier 3_InterChrLD": {
        "tower_color": "#8E24AA",   # Purple tower for demoted InterChr-LD shadows
        "peak_color": "#6A1B9A",
        "box_bg": "#F3E5F5",
        "marker": "X",              # Bold Cross
        "peak_size": 48,
        "tower_size": 6.2,
        "zorder": 7,
        "short": "T3-LD",
        "legend": "Tier 3 Demoted InterChr-LD (Purple X)",
    },
}

TE_KEYWORDS = ("transposon", "retrotransposon", "Ty3-gypsy", "Ty1-copia", "CACTA", "Centromere")


def fmt_p(val):
    try:
        v = float(val)
        if math.isnan(v) or math.isinf(v):
            return "NA"
        return "{:.2e}".format(v) if v < 1e-3 else "{:.4f}".format(v)
    except Exception:
        return "NA"


def ascii_clean_symbol(sym, max_len=18):
    if not sym:
        return ""
    s = str(sym).split("|")[0].split(";")[0].strip()
    s = re.sub(r"[^\x20-\x7E]+", "", s).strip(" ()/-_,")
    if len(s) > max_len:
        cut = s[:max_len].rsplit(" ", 1)[0]
        s = cut if len(cut) >= 8 else s[:max_len]
    return s


def save_fig_formats(fig, base_path_no_ext, formats, dpi=300):
    saved = []
    for fmt in formats:
        f = fmt.lower().strip(".")
        out = Path("{}.{}".format(base_path_no_ext, f))
        if f in ("png", "jpg", "jpeg", "tif", "tiff"):
            fig.savefig(str(out), dpi=dpi)
        else:
            fig.savefig(str(out))
        saved.append(out)
    return saved


def build_styled_xlsx(path, sheets):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    hfill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    hfont = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    bfont = Font(name="Calibri", size=10)
    fills = {
        "Tier 1": PatternFill(start_color="FADBD8", end_color="FADBD8", fill_type="solid"),
        "Tier 2": PatternFill(start_color="FDEBD0", end_color="FDEBD0", fill_type="solid"),
        "Tier 3": PatternFill(start_color="D1F2EB", end_color="D1F2EB", fill_type="solid"),
        "Tier 3_InterChrLD": PatternFill(start_color="EBDEF0", end_color="EBDEF0", fill_type="solid"),
        "High_Group": PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid"),
        "Low_Group": PatternFill(start_color="FCE4D6", end_color="FCE4D6", fill_type="solid"),
        "Nearest_Candidate": PatternFill(start_color="E3F2FD", end_color="E3F2FD", fill_type="solid"),
    }
    for sname, cols, rows in sheets:
        ws = wb.create_sheet(title=sname[:31])
        ws.append(cols)
        for ci in range(1, len(cols) + 1):
            c = ws.cell(row=1, column=ci)
            c.fill = hfill
            c.font = hfont
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        widths = [len(str(c)) + 4 for c in cols]
        for ri, row in enumerate(rows, start=2):
            vals = [row.get(c, "") for c in cols]
            ws.append(vals)
            tag = str(row.get("Plot_Tier_Key", row.get("Evidence_Tier", row.get("Group", row.get("Role", "")))))
            hl = fills.get(tag)
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl and ri <= 500:
                    cell.fill = hl
                s = str(v) if v is not None else ""
                if len(s) + 2 > widths[ci - 1]:
                    widths[ci - 1] = min(len(s) + 2, 48)
        ws.freeze_panes = "A2"
        if cols:
            ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for ci, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = max(10, min(w, 48))
    wb.save(str(path))


def load_known_genes_catalog(xlsx_path):
    """
    Load cloned rice functional genes from 'known gene lists-(geneID).xlsx' sheet '汇总',
    merging ALL trait category rows belonging to the same gene so no trait tag is dropped!
    """
    by_chr = defaultdict(list)
    by_msu = {}
    if not xlsx_path.is_file():
        return by_chr, by_msu
    msu_re = re.compile(r"LOC_Os\d{2}g\d{5}", re.IGNORECASE)
    wb = openpyxl.load_workbook(str(xlsx_path), read_only=True, data_only=True)
    if "汇总" not in wb.sheetnames:
        return by_chr, by_msu
    ws = wb["汇总"]
    merged = {}
    for idx, row in enumerate(ws.iter_rows(values_only=True)):
        if idx == 0 or not row:
            continue
        sym_raw = row[6] if len(row) > 6 and row[6] else (row[1] if len(row) > 1 else "")
        sym = ascii_clean_symbol(sym_raw, max_len=16)
        msu_raw = str(row[8] or "") if len(row) > 8 else ""
        m = msu_re.search(msu_raw)
        msu = m.group(0) if m else ""
        if not msu:
            m2 = msu_re.search(str(row[7] or "")) if len(row) > 7 else None
            msu = m2.group(0) if m2 else ""
        c_raw = row[10] if len(row) > 10 and row[10] is not None else (row[9] if len(row) > 9 else None)
        mc = re.search(r"(\d+)", str(c_raw or ""))
        if not mc:
            continue
        c = int(mc.group(1))
        if not (1 <= c <= 12):
            continue
        try:
            s = int(float(row[11]))
            e = int(float(row[12]))
        except Exception:
            continue
        if s > e:
            s, e = e, s
        t_raw = str(row[3] or "").strip() if len(row) > 3 else ""
        t_tokens = {p.strip() for p in t_raw.replace("；", ";").split(";") if p.strip()}
        key = (c, msu or sym, s)
        if key not in merged:
            merged[key] = {
                "chr": c, "start": s, "end": e, "mid": (s + e) // 2,
                "symbol": sym or msu, "msu": msu, "traits_set": set(t_tokens),
            }
        else:
            merged[key]["traits_set"].update(t_tokens)
            if sym and (not merged[key]["symbol"] or merged[key]["symbol"].startswith("LOC_")):
                merged[key]["symbol"] = sym
    wb.close()
    for entry in merged.values():
        entry["traits_cn"] = "; ".join(sorted(entry["traits_set"]))
        by_chr[entry["chr"]].append(entry)
        if entry["msu"] and entry["msu"] not in by_msu:
            by_msu[entry["msu"]] = entry
    return by_chr, by_msu


def find_nearby_known_symbols(c, start_bp, end_bp, rep_bp, known_by_chr, trait_category="", match_category=True, flank_bp=50000):
    """
    Find known cloned rice genes overlapping [start_bp - flank, end_bp + flank].
    Returns (matched_symbols, all_symbols). When match_category=True, matched_symbols only keeps
    genes whose functional trait category aligns with the plotted trait's biological category!
    """
    allowed_tags = CATEGORY_TO_KNOWN_TAGS.get(trait_category, set())
    lo, hi = start_bp - flank_bp, end_bp + flank_bp
    matched_hits, all_hits = [], []
    for g in known_by_chr.get(c, []):
        if g["end"] >= lo and g["start"] <= hi:
            dist = abs(g["mid"] - rep_bp)
            is_match = bool(allowed_tags and (g["traits_set"] & allowed_tags))
            all_hits.append((0 if is_match else 1, dist, g["symbol"]))
            if is_match:
                matched_hits.append((dist, g["symbol"]))
    matched_hits.sort(key=lambda x: x[0])
    all_hits.sort(key=lambda x: (x[0], x[1]))

    def _dedup(seq):
        out = []
        for s in seq:
            if s and s not in out:
                out.append(s)
        return out

    matched_syms = _dedup([x[1] for x in matched_hits])
    all_syms = _dedup([x[2] for x in all_hits])
    display_syms = matched_syms if (match_category and allowed_tags) else all_syms
    return display_syms, all_syms


def resolve_selected_traits(raw_traits, overview_rows):
    all_traits = [r["Trait"] for r in overview_rows]
    idx_to_tr = {int(r["序号"]): r["Trait"] for r in overview_rows}
    if isinstance(raw_traits, str):
        s = raw_traits.strip()
        if s.upper() == "ALL":
            return all_traits
        tokens = [t.strip() for t in s.split(",") if t.strip()]
    elif isinstance(raw_traits, (list, tuple)):
        if len(raw_traits) == 1 and str(raw_traits[0]).strip().upper() == "ALL":
            return all_traits
        tokens = [str(t).strip() for t in raw_traits if str(t).strip()]
    else:
        return all_traits[:4]

    chosen = []
    for tok in tokens:
        if re.fullmatch(r"\d+-\d+", tok):
            a, b = [int(v) for v in tok.split("-")]
            for k in range(min(a, b), max(a, b) + 1):
                if k in idx_to_tr and idx_to_tr[k] not in chosen:
                    chosen.append(idx_to_tr[k])
        elif tok.isdigit():
            k = int(tok)
            if k in idx_to_tr and idx_to_tr[k] not in chosen:
                chosen.append(idx_to_tr[k])
            else:
                raise ValueError("Trait index {} out of range (1..40). Run --list-traits to inspect.".format(k))
        elif tok in all_traits:
            if tok not in chosen:
                chosen.append(tok)
        else:
            matches = [t for t in all_traits if t.lower() == tok.lower() or t.lower().startswith(tok.lower())]
            if len(matches) == 1:
                if matches[0] not in chosen:
                    chosen.append(matches[0])
            else:
                raise ValueError("Unknown trait '{}'. Run with --list-traits to see all 40 valid Trait IDs.".format(tok))
    if not chosen:
        raise ValueError("No traits selected! Check 'traits' in config or --traits argument.")
    return chosen


def read_gwas_fast(gwas_path):
    df = pd.read_csv(
        str(gwas_path),
        sep="\t",
        usecols=["SNP", "CHR", "BP", "P"],
        dtype={"SNP": str, "CHR": np.int16, "BP": np.int32, "P": np.float64},
    )
    df = df[(df["CHR"] >= 1) & (df["CHR"] <= 12) & (df["P"] > 0) & df["P"].notna()].copy()
    p_clipped = np.maximum(df["P"].to_numpy(), 1e-300)
    df["MLOGP"] = -np.log10(p_clipped)
    offsets = np.array([CHR_OFFSET.get(i, 0) for i in range(13)], dtype=np.int64)
    df["GX"] = offsets[df["CHR"].to_numpy()] + df["BP"].to_numpy()
    return df


def read_lambda_gc(pipe, model, trait):
    lj = pipe / "output/Stage04_SingleLocus_LMM/std/{}.{}.lambda.json".format(model, trait)
    if lj.is_file():
        try:
            d = json.loads(lj.read_text(encoding="utf-8"))
            for k in ("lambda_gc", "lambda", "Lambda_GC"):
                if k in d and d[k] is not None:
                    return "{:.3f}".format(float(d[k]))
        except Exception:
            pass
    return "NA"


def prepare_trait_qtl_overlay(
    df_gwas, trait_qtls, selected_tiers, show_interchr_ld, known_by_chr,
    trait_category="", match_category=True, tower_min_mlogp=3.5
):
    n = len(df_gwas)
    snp_tier_code = np.zeros(n, dtype=np.int8)
    code_map = {"Tier 3_InterChrLD": 1, "Tier 3": 2, "Tier 2": 3, "Tier 1": 4}

    ch_arr = df_gwas["CHR"].to_numpy()
    bp_arr = df_gwas["BP"].to_numpy()
    ml_arr = df_gwas["MLOGP"].to_numpy()
    gx_arr = df_gwas["GX"].to_numpy()
    snp_arr = df_gwas["SNP"].to_numpy()

    chr_indices = {}
    for c in range(1, 13):
        idx = np.flatnonzero(ch_arr == c)
        if len(idx):
            chr_indices[c] = idx

    peak_records = []
    tier_set = {"Tier {}".format(t) for t in selected_tiers}

    for q in trait_qtls:
        ev = q["Evidence_Tier"]
        if ev not in tier_set:
            continue
        qc = q.get("QC_Flag", "PASS")
        if ev == "Tier 3" and qc != "PASS":
            if not show_interchr_ld:
                continue
            pkey = "Tier 3_InterChrLD"
        else:
            pkey = ev

        c = int(q["CHR"])
        s_bp, e_bp, rep_bp = int(q["Start"]), int(q["End"]), int(q["Rep_BP"])
        c_idx = chr_indices.get(c)
        if c_idx is None:
            continue
        c_bps = bp_arr[c_idx]
        in_win = (c_bps >= max(1, s_bp - 10000)) & (c_bps <= e_bp + 10000)
        win_idx = c_idx[in_win]
        if len(win_idx) == 0:
            best_i = c_idx[int(np.argmin(np.abs(c_bps - rep_bp)))]
            n1e5 = 0
        else:
            tcode = code_map[pkey]
            tower_idx = win_idx[ml_arr[win_idx] >= tower_min_mlogp]
            if len(tower_idx):
                snp_tier_code[tower_idx] = np.maximum(snp_tier_code[tower_idx], tcode)
            best_i = win_idx[int(np.argmax(ml_arr[win_idx]))]
            n1e5 = int(np.sum(ml_arr[win_idx] >= 5.0))

        disp_syms, all_syms = find_nearby_known_symbols(
            c, s_bp, e_bp, int(bp_arr[best_i]), known_by_chr,
            trait_category=trait_category, match_category=match_category,
        )
        peak_records.append({
            "Trait": q["Trait"],
            "QTL_ID": q["QTL_ID"],
            "Evidence_Tier": ev,
            "Plot_Tier_Key": pkey,
            "QC_Flag": qc,
            "CHR": c,
            "Start": s_bp,
            "End": e_bp,
            "Model_Peak_SNP": str(snp_arr[best_i]),
            "Model_Peak_BP": int(bp_arr[best_i]),
            "Model_Peak_GX": int(gx_arr[best_i]),
            "Model_Peak_mlogP": round(float(ml_arr[best_i]), 3),
            "n_SNPs_1e5": n1e5,
            "Master_Min_P": q.get("Min_P", ""),
            "N_CampA": q.get("N_CampA", ""),
            "N_CampB": q.get("N_CampB", ""),
            "Matched_Known_Gene": "; ".join(disp_syms),
            "All_Known_Genes_50kb": "; ".join(all_syms),
            "Top_Prioritized_Genes": q.get("Top_Prioritized_Genes", ""),
        })

    return snp_tier_code, peak_records


# ==============================================================================
# GEOMETRIC COLLISION-FREE ENGINE + PIECEWISE BROKEN Y-AXIS (//)
# ==============================================================================
class PiecewiseYTransform:
    """
    Optional publication broken Y-axis transform on a single Matplotlib Axes:
    Keeps [0, y_split] at 1:1 full resolution (70% height) while compressing
    super-high peaks (y > y_split, e.g. GSE5 = 30.3) cleanly into the upper 30%
    with classic '//' break slashes on the Y-axis spine.
    """
    def __init__(self, ymax_data, y_break_cfg="auto", bonf_y=7.91):
        self.ymax_data = float(ymax_data)
        self.active = False
        self.y_split = 12.0
        self.gap = 0.85
        self.upper_top = 17.5
        self.raw_upper_max = max(self.ymax_data * 1.12, 20.0)

        if y_break_cfg is False or str(y_break_cfg).lower() in ("false", "none", "off", "0"):
            self.active = False
        elif str(y_break_cfg).lower() == "auto":
            if self.ymax_data >= 18.0:
                self.active = True
                self.y_split = max(11.0, math.ceil(bonf_y + 3.0))
        else:
            try:
                sp = float(y_break_cfg)
                if self.ymax_data > sp + 4.0:
                    self.active = True
                    self.y_split = sp
            except Exception:
                self.active = False

        if self.active:
            self.raw_upper_max = max(self.y_split + 8.0, math.ceil(self.ymax_data / 5.0) * 5.0)
            self.upper_band_h = self.y_split * 0.42
            self.upper_top = self.y_split + self.gap + self.upper_band_h
            self.scale_hi = self.upper_band_h / max(1.0, self.raw_upper_max - self.y_split)

    def fwd(self, y):
        if not self.active:
            return y
        arr = np.asarray(y, dtype=np.float64)
        out = np.where(arr <= self.y_split, arr, self.y_split + self.gap + (arr - self.y_split) * self.scale_hi)
        return float(out) if np.ndim(y) == 0 else out

    def max_plot_y(self, show_labels=True):
        if self.active:
            return self.upper_top * (1.20 if show_labels else 1.08)
        base = max(10.2, self.ymax_data)
        return base * (1.36 if show_labels else 1.16)

    def apply_ticks_and_break_marks(self, ax):
        if not self.active:
            return
        low_step = 2 if self.y_split <= 12 else 3
        low_ticks = list(range(0, int(self.y_split) + 1, low_step))
        hi_step = 5 if (self.raw_upper_max - self.y_split) <= 25 else 10
        first_hi = int(math.ceil((self.y_split + 2.0) / hi_step) * hi_step)
        hi_ticks = list(range(first_hi, int(self.raw_upper_max) + 1, hi_step))
        if not hi_ticks or hi_ticks[-1] < self.ymax_data - hi_step * 0.5:
            hi_ticks.append(int(math.ceil(self.ymax_data)))

        t_pos = [float(v) for v in low_ticks] + [self.fwd(float(v)) for v in hi_ticks]
        t_lbl = [str(v) for v in low_ticks] + [str(v) for v in hi_ticks]
        ax.set_yticks(t_pos)
        ax.set_yticklabels(t_lbl)

        # Draw crisp publication '//' diagonal break marks on the left spine + subtle white break gap
        y_lo_g = self.y_split + 0.12
        y_hi_g = self.y_split + self.gap - 0.12
        ax.axhspan(y_lo_g, y_hi_g, color="white", alpha=0.92, zorder=6)
        ax.axhline(y_lo_g, color="#90A4AE", lw=0.65, ls=(0, (3, 3)), alpha=0.75, zorder=6.5)
        ax.axhline(y_hi_g, color="#90A4AE", lw=0.65, ls=(0, (3, 3)), alpha=0.75, zorder=6.5)
        trans = ax.get_yaxis_transform()  # x in axes coords, y in data coords
        dx = 0.0085
        dy = 0.22
        for yb in (y_lo_g, y_hi_g):
            ax.plot([-dx, dx], [yb - dy, yb + dy], transform=trans, color="#1F2937", lw=1.15, clip_on=False, zorder=15)


def _rects_intersect(r1, r2, pad=0.0):
    return not (
        (r1[2] + pad <= r2[0]) or (r2[2] + pad <= r1[0]) or
        (r1[3] + pad <= r2[1]) or (r2[3] + pad <= r1[1])
    )


def _ccw(ax, ay, bx, by, cx, cy):
    return (cy - ay) * (bx - ax) - (by - ay) * (cx - ax)


def _segments_intersect(p1, p2, q1, q2):
    """Strict proper intersection test between two 2D segments."""
    x1, y1 = p1; x2, y2 = p2
    x3, y3 = q1; x4, y4 = q2
    if max(x1, x2) < min(x3, x4) or max(x3, x4) < min(x1, x2) or max(y1, y2) < min(y3, y4) or max(y3, y4) < min(y1, y2):
        return False
    d1 = _ccw(x1, y1, x2, y2, x3, y3)
    d2 = _ccw(x1, y1, x2, y2, x4, y4)
    d3 = _ccw(x3, y3, x4, y4, x1, y1)
    d4 = _ccw(x3, y3, x4, y4, x2, y2)
    return ((d1 > 0 and d2 < 0) or (d1 < 0 and d2 > 0)) and ((d3 > 0 and d4 < 0) or (d3 < 0 and d4 > 0))


def _segment_intersects_rect(p1, p2, rect, shrink=0.002):
    """True if segment p1->p2 passes through or clips inside rectangle (x0, y0, x1, y1)."""
    rx0, ry0, rx1, ry1 = rect[0] - shrink, rect[1] - shrink, rect[2] + shrink, rect[3] + shrink
    x1, y1 = p1; x2, y2 = p2
    # Endpoint inside rect
    if (rx0 <= x1 <= rx1 and ry0 <= y1 <= ry1) or (rx0 <= x2 <= rx1 and ry0 <= y2 <= ry1):
        return True
    if max(x1, x2) < rx0 or min(x1, x2) > rx1 or max(y1, y2) < ry0 or min(y1, y2) > ry1:
        return False
    edges = [
        ((rx0, ry0), (rx1, ry0)),
        ((rx1, ry0), (rx1, ry1)),
        ((rx1, ry1), (rx0, ry1)),
        ((rx0, ry1), (rx0, ry0)),
    ]
    return any(_segments_intersect(p1, p2, e0, e1) for e0, e1 in edges)


def place_manhattan_labels_smart(
    ax, chosen_peaks, gx_plot, y_plot, xlim, ylim, y_tf,
    show_known=True, label_style="compact", compact=False, legend_rect_ax=None
):
    """
    Pixel-exact deterministic Manhattan label placer:
      1. Builds 300-bin 2D data skyline so NO box ever sits on top of a SNP tower!
      2. Measures exact rendered pixel (w, h) of every box via renderer (NO out-of-bounds clips!).
      3. Runs order-preserving 1D horizontal fan-out so adjacent peaks split left/right ('Y-shape')
         instead of stacking vertically on top of each other's arrows!
      4. Enforces strict non-intersection against: data skyline, legend box, other boxes,
         AND arrow-vs-box + arrow-vs-arrow segment crossing!
    """
    if not chosen_peaks:
        return []

    x0_lim, x1_lim = xlim
    y0_lim, y1_lim = ylim
    x_span = max(1.0, x1_lim - x0_lim)
    y_span = max(1.0, y1_lim - y0_lim)

    # 1. Build dilated 300-bin data skyline in normalized axes coordinates [0, 1]
    nbins = 300
    skyline = np.zeros(nbins, dtype=np.float64)
    u_pts = (gx_plot - x0_lim) / x_span
    v_pts = (y_plot - y0_lim) / y_span
    valid = (u_pts >= 0.0) & (u_pts < 1.0) & (v_pts >= 0.08)
    if np.any(valid):
        bins = np.clip((u_pts[valid] * nbins).astype(np.int32), 0, nbins - 1)
        np.maximum.at(skyline, bins, v_pts[valid])
    # Also include peak summits explicitly
    for pr in chosen_peaks:
        u_p = (float(pr["Model_Peak_GX"]) - x0_lim) / x_span
        v_p = (y_tf.fwd(float(pr["Model_Peak_mlogP"])) - y0_lim) / y_span
        bi = int(np.clip(u_p * nbins, 0, nbins - 1))
        skyline[bi] = max(skyline[bi], v_p + 0.025)
    # Dilate horizontally by +/-2 bins (~0.7% width halo around tall towers)
    sky_dil = skyline.copy()
    for shift in (-2, -1, 1, 2):
        sky_dil = np.maximum(sky_dil, np.roll(skyline, shift))
    sky_dil[:2] = np.maximum(sky_dil[:2], skyline[:2])
    sky_dil[-2:] = np.maximum(sky_dil[-2:], skyline[-2:])

    def max_sky_in(u_lo, u_hi):
        b0 = int(np.clip(math.floor(u_lo * nbins), 0, nbins - 1))
        b1 = int(np.clip(math.ceil(u_hi * nbins), 0, nbins - 1))
        return float(sky_dil[b0:b1 + 1].max()) if b1 >= b0 else 0.0

    # 2. Build label strings (compact 2-line OR numbered mode) and measure exact rendered size
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv_ax = ax.transAxes.inverted()

    fontsize = (6.4 if compact else 7.2) if label_style == "compact" else (6.8 if compact else 7.8)
    items = []
    # Sort strictly left-to-right by genomic x
    ordered = sorted(chosen_peaks, key=lambda r: (r["Model_Peak_GX"], -r["Model_Peak_mlogP"]))
    number_key_rows = []
    for idx_i, pr in enumerate(ordered, start=1):
        pk = pr["Plot_Tier_Key"]
        st = TIER_STYLE[pk]
        coord_short = "Chr{}:{:.2f}Mb".format(pr["CHR"], pr["Model_Peak_BP"] / 1e6)
        ks = pr["Matched_Known_Gene"].split(";")[0].strip() if (show_known and pr["Matched_Known_Gene"]) else ""

        if label_style == "number":
            txt = str(idx_i)
            desc = "{} ({}, {})".format(ks, coord_short, st["short"]) if ks else "{} ({})".format(coord_short, st["short"])
            number_key_rows.append((idx_i, desc, st["peak_color"]))
            boxstyle = "circle,pad=0.22"
        else:
            txt = "{}\n{}".format(ks, coord_short) if ks else coord_short
            boxstyle = "round,pad=0.20"

        # Probe exact pixel bbox
        probe = ax.text(
            0.5, 0.5, txt, transform=ax.transAxes, fontsize=fontsize, fontweight="bold",
            ha="center", va="center", linespacing=1.08,
            bbox=dict(boxstyle=boxstyle, facecolor=st["box_bg"], edgecolor=st["peak_color"], lw=0.75),
            alpha=0.0,
        )
        bb_px = probe.get_window_extent(renderer=renderer)
        bb_ax = inv_ax.transform_bbox(bb_px)
        probe.remove()

        u_anc = (float(pr["Model_Peak_GX"]) - x0_lim) / x_span
        v_anc = (y_tf.fwd(float(pr["Model_Peak_mlogP"])) - y0_lim) / y_span
        items.append({
            "pr": pr, "st": st, "txt": txt, "boxstyle": boxstyle,
            "u": u_anc, "v": v_anc,
            "w": float(bb_ax.width) + 0.008,
            "h": float(bb_ax.height) + 0.012,
            "cx_pref": u_anc,
        })

    # 3. Order-preserving 1D horizontal fan-out so adjacent close peaks split cleanly left/right
    k = len(items)
    gap_x = 0.012
    for it in items:
        it["cx_pref"] = max(it["w"] / 2.0 + 0.012, min(1.0 - it["w"] / 2.0 - 0.012, it["u"]))
    for _ in range(45):
        changed = False
        for i in range(k - 1):
            a, b = items[i], items[i + 1]
            # Only push apart aggressively if anchors are close enough that vertical stacking would cross arrows
            min_sep = (a["w"] + b["w"]) / 2.0 + gap_x
            if (b["cx_pref"] - a["cx_pref"]) < min_sep:
                overlap = (min_sep - (b["cx_pref"] - a["cx_pref"])) * 0.52
                a["cx_pref"] -= overlap
                b["cx_pref"] += overlap
                changed = True
        for it in items:
            it["cx_pref"] = max(it["w"] / 2.0 + 0.012, min(1.0 - it["w"] / 2.0 - 0.012, it["cx_pref"]))
        if not changed:
            break

    # 4. Exact 2D placement checking: bounds + skyline + legend + boxes + arrow-vs-box + arrow-vs-arrow
    placed_boxes = []   # list of (x0, y0, x1, y1)
    placed_segs = []    # list of ((u, v), (tx_end, ty_end))
    placements = []

    # Place tallest peaks first? Actually placing left-to-right (monotonic) keeps fan-out clean;
    # we test candidate grid around (cx_pref, local_skyline + margin) and minimize distance!
    x_shifts = [0.0, -0.02, 0.02, -0.045, 0.045, -0.075, 0.075, -0.11, 0.11, -0.15, 0.15]
    for it in items:
        w, h = it["w"], it["h"]
        u, v = it["u"], it["v"]
        cx_p = it["cx_pref"]
        best = None
        best_cost = 1e18

        for dx in x_shifts:
            cx = max(w / 2.0 + 0.012, min(1.0 - w / 2.0 - 0.012, cx_p + dx))
            bx0, bx1 = cx - w / 2.0, cx + w / 2.0
            local_sky = max_sky_in(bx0, bx1)
            # Box bottom must clear BOTH its own peak summit AND every SNP tower underneath it!
            min_cy = max(v + 0.055 + h / 2.0, local_sky + 0.032 + h / 2.0)
            y_levels = [min_cy + step * 0.036 for step in range(16)]

            for cy in y_levels:
                by0, by1 = cy - h / 2.0, cy + h / 2.0
                if by1 > 0.978:
                    continue
                cand_rect = (bx0, by0, bx1, by1)
                # Legend collision check
                if legend_rect_ax is not None and _rects_intersect(cand_rect, legend_rect_ax, pad=0.010):
                    continue
                # Box-box collision check
                if any(_rects_intersect(cand_rect, pb, pad=0.008) for pb in placed_boxes):
                    continue

                # Leader segment from slightly above peak summit to box bottom center
                seg_start = (u, v + 0.018)
                seg_end = (cx, by0 - 0.004)
                if seg_end[1] <= seg_start[1]:
                    seg_start = (u, v + 0.008)

                # Hard check: my leader segment must NOT pierce any existing box,
                # existing leader segments must NOT pierce my box,
                # and my leader segment must NOT cross any existing leader segment!
                if any(_segment_intersects_rect(seg_start, seg_end, pb, shrink=0.012) for pb in placed_boxes):
                    continue
                if any(_segment_intersects_rect(ps0, ps1, cand_rect, shrink=0.012) for ps0, ps1 in placed_segs):
                    continue
                if any(_segments_intersect(seg_start, seg_end, ps0, ps1) for ps0, ps1 in placed_segs):
                    continue

                # Prefer minimal horizontal drift from peak and compact vertical height
                cost = 2.4 * abs(cx - u) + 1.0 * abs(cx - cx_p) + 1.35 * (cy - v)
                if cost < best_cost:
                    best_cost = cost
                    best = (cx, cy, cand_rect, seg_start, seg_end)
                    break  # lowest valid y for this dx is optimal for this dx

        if best is None:
            # Graceful fallback: place strictly above highest obstacle at cx_p
            cx = cx_p
            bx0, bx1 = cx - w / 2.0, cx + w / 2.0
            top_y = max([v + 0.07, max_sky_in(bx0, bx1) + 0.04] +
                        [pb[3] + 0.015 for pb in placed_boxes if not (bx1 <= pb[0] or pb[2] <= bx0)])
            cy = min(0.965 - h / 2.0, top_y + h / 2.0)
            cand_rect = (bx0, cy - h / 2.0, bx1, cy + h / 2.0)
            best = (cx, cy, cand_rect, (u, v + 0.015), (cx, cy - h / 2.0 - 0.004))

        cx, cy, rect, s0, s1 = best
        placed_boxes.append(rect)
        placed_segs.append((s0, s1))
        placements.append((it, cx, cy))

    # 5. Render final collision-free callout boxes & clean pointer lines
    for it, cx, cy in placements:
        st = it["st"]
        ax.annotate(
            it["txt"],
            xy=(it["u"], it["v"]), xycoords=ax.transAxes,
            xytext=(cx, cy), textcoords=ax.transAxes,
            fontsize=fontsize, fontweight="bold", color=st["peak_color"],
            ha="center", va="center", linespacing=1.08,
            bbox=dict(boxstyle=it["boxstyle"], facecolor=st["box_bg"], edgecolor=st["peak_color"], lw=0.75, alpha=0.96),
            arrowprops=dict(arrowstyle="-", color=st["peak_color"], lw=0.80, shrinkA=0, shrinkB=5, alpha=0.85),
            zorder=14,
        )

    return number_key_rows


def draw_tiered_manhattan_on_ax(
    ax, df_gwas, snp_tier_code, peak_records, bonf_y, peff_y,
    selected_tiers, show_interchr_ld,
    show_labels=True, show_known=True, max_labels=10,
    tier_label_mins=None, label_style="compact", y_break_cfg="auto",
    pin_labels=None, compact=False, draw_local_legend=False
):
    """
    Render background chromosomes + colored Tier 1/2/3 SNP towers + distinct summit markers
    + optional broken Y-axis (//) + pixel-exact collision-free annotations.
    """
    ch_arr = df_gwas["CHR"].to_numpy()
    gx_arr = df_gwas["GX"].to_numpy()
    ml_arr = df_gwas["MLOGP"].to_numpy()

    ymax_data = float(ml_arr.max()) if len(ml_arr) else bonf_y + 2.0
    y_tf = PiecewiseYTransform(ymax_data, y_break_cfg=y_break_cfg, bonf_y=bonf_y)
    y_plot_all = y_tf.fwd(ml_arr)

    # Subsample dense low background (MLOGP < 2.0)
    bg_mask = snp_tier_code == 0
    keep_bg = bg_mask & ((ml_arr >= 2.0) | ((np.arange(len(df_gwas)) % 35) == 0))
    odd_bg = keep_bg & ((ch_arr % 2) == 1)
    even_bg = keep_bg & ((ch_arr % 2) == 0)

    bg_sz = 2.4 if compact else 3.5
    ax.scatter(gx_arr[odd_bg], y_plot_all[odd_bg], s=bg_sz, c="#54728C", alpha=0.55, edgecolors="none", rasterized=True, zorder=1)
    ax.scatter(gx_arr[even_bg], y_plot_all[even_bg], s=bg_sz, c="#A3B8CC", alpha=0.55, edgecolors="none", rasterized=True, zorder=1)

    # Colored QTL SNP towers (bottom to top priority)
    for code_val, pkey in [(1, "Tier 3_InterChrLD"), (2, "Tier 3"), (3, "Tier 2"), (4, "Tier 1")]:
        tmask = snp_tier_code == code_val
        if np.any(tmask):
            st = TIER_STYLE[pkey]
            tsz = st["tower_size"] * (0.72 if compact else 1.0)
            ax.scatter(
                gx_arr[tmask], y_plot_all[tmask],
                s=tsz, c=st["tower_color"], alpha=0.86, edgecolors="none",
                rasterized=True, zorder=st["zorder"] - 4,
            )

    # Threshold lines
    ax.axhline(y_tf.fwd(bonf_y), color="#C62828", lw=0.95 if not compact else 0.8, ls="--", alpha=0.85, zorder=2)
    ax.axhline(y_tf.fwd(peff_y), color="#546E7A", lw=0.85 if not compact else 0.7, ls=":", alpha=0.85, zorder=2)

    # Distinct summit markers for each Tier
    by_key = defaultdict(list)
    for pr in peak_records:
        by_key[pr["Plot_Tier_Key"]].append(pr)

    for pkey in ("Tier 3_InterChrLD", "Tier 3", "Tier 2", "Tier 1"):
        pts = by_key.get(pkey, [])
        if not pts:
            continue
        st = TIER_STYLE[pkey]
        pxs = [p["Model_Peak_GX"] for p in pts]
        pys = [y_tf.fwd(p["Model_Peak_mlogP"]) for p in pts]
        msz = st["peak_size"] * (0.72 if compact else 1.0)
        ax.scatter(
            pxs, pys,
            s=msz, marker=st["marker"], c=st["peak_color"],
            edgecolors="white", linewidths=0.55 if not compact else 0.4,
            alpha=0.96, zorder=st["zorder"],
        )

    xlim = (-CHR_GAP * 0.45, TOTAL_SPAN + CHR_GAP * 0.45)
    ylim = (0.0, y_tf.max_plot_y(show_labels=show_labels))
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xticks([CHR_CENTER[ch] for ch in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(ch) for ch in range(1, 13)], fontweight="bold", fontsize=7.8 if compact else 8.8)
    y_tf.apply_ticks_and_break_marks(ax)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.28)

    # Render local legend FIRST (if requested) so we measure its exact forbidden rectangle!
    legend_rect_ax = None
    if draw_local_legend:
        handles = make_tier_legend_handles(selected_tiers, show_interchr_ld, bonf_y=bonf_y, peff_y=peff_y, counts_by_key=by_key)
        leg = ax.legend(handles=handles, loc="upper right", fontsize=7.2, ncol=2, frameon=True, facecolor="white", framealpha=0.94)
        ax.figure.canvas.draw()
        r_px = leg.get_window_extent(ax.figure.canvas.get_renderer())
        r_ax = ax.transAxes.inverted().transform_bbox(r_px)
        legend_rect_ax = (float(r_ax.x0), float(r_ax.y0), float(r_ax.x1), float(r_ax.y1))

    # Choose eligible peaks for text callouts (filtering low noise peaks & supporting pin_labels whitelist)
    number_key_rows = []
    if show_labels and max_labels > 0 and peak_records:
        pin_set = {str(x).strip().lower() for x in (pin_labels or []) if str(x).strip()}
        prio_ord = {"Tier 1": 0, "Tier 2": 1, "Tier 3": 2, "Tier 3_InterChrLD": 3}
        cands = []
        for pr in peak_records:
            pk = pr["Plot_Tier_Key"]
            ml = float(pr["Model_Peak_mlogP"])
            if pin_set:
                qid_l = pr["QTL_ID"].lower()
                syms_l = {s.strip().lower() for s in (pr["Matched_Known_Gene"] + ";" + pr["All_Known_Genes_50kb"]).split(";") if s.strip()}
                if (qid_l in pin_set) or any(p in qid_l for p in pin_set) or bool(pin_set & syms_l):
                    cands.append(pr)
                continue
            # Independent per-Tier significance thresholds (freely adjustable down to 0 or up)
            tmins = tier_label_mins or {"Tier 1": 4.0, "Tier 2": 4.8, "Tier 3": 6.0, "Tier 3_InterChrLD": 7.0}
            if ml >= float(tmins.get(pk, 6.0)):
                cands.append(pr)

        cands.sort(key=lambda r: (prio_ord.get(r["Plot_Tier_Key"], 9), -float(r["Model_Peak_mlogP"])))
        chosen = cands[:max_labels]
        # Pass thinned high points (>= 2.0) to build fast accurate skyline
        hi_mask = ml_arr >= 2.0
        number_key_rows = place_manhattan_labels_smart(
            ax, chosen, gx_arr[hi_mask], y_plot_all[hi_mask], xlim, ylim, y_tf,
            show_known=show_known, label_style=label_style, compact=compact,
            legend_rect_ax=legend_rect_ax,
        )

    return by_key, number_key_rows, y_tf.active


def make_tier_legend_handles(selected_tiers, show_interchr_ld, bonf_y=7.91, peff_y=6.92, counts_by_key=None):
    handles = []
    for t in sorted(selected_tiers):
        pkey = "Tier {}".format(t)
        st = TIER_STYLE[pkey]
        lbl = st["legend"]
        if counts_by_key is not None:
            lbl = "{} (n={})".format(lbl, len(counts_by_key.get(pkey, [])))
        handles.append(
            mlines.Line2D([], [], color=st["peak_color"], marker=st["marker"], linestyle="None",
                          markersize=9.5 if st["marker"] == "*" else 7.2, markeredgecolor="white",
                          markeredgewidth=0.5, label=lbl)
        )
    if 3 in selected_tiers and show_interchr_ld:
        st = TIER_STYLE["Tier 3_InterChrLD"]
        n_ld = len(counts_by_key.get("Tier 3_InterChrLD", [])) if counts_by_key is not None else None
        if n_ld is None or n_ld > 0:
            lbl = "{} (n={})".format(st["legend"], n_ld) if n_ld is not None else st["legend"]
            handles.append(
                mlines.Line2D([], [], color=st["peak_color"], marker=st["marker"], linestyle="None",
                              markersize=7.2, markeredgecolor="white", markeredgewidth=0.5, label=lbl)
            )
    handles.append(mlines.Line2D([], [], color="#C62828", ls="--", lw=1.0, label="Bonferroni ({:.2f})".format(bonf_y)))
    handles.append(mlines.Line2D([], [], color="#546E7A", ls=":", lw=0.95, label="M_eff ({:.2f})".format(peff_y)))
    return handles


# ==============================================================================
# MODULE 1: PHENOTYPE DISTRIBUTION & SUBSPECIES / SUBPOP BOXPLOTS
# ==============================================================================
def run_module_phenotype(selected_traits, ov_map, phe_df, meta_df, subpop_df, out_dir, formats, dpi):
    pdir = out_dir / "01_Phenotype_and_Subspecies"
    pdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2026)

    for tr in selected_traits:
        if tr not in phe_df.columns:
            continue
        y = phe_df[tr].dropna()
        en_lbl = TRAIT_EN_META.get(tr, tr)
        h2 = ov_map.get(tr, {}).get("广义遗传力H2", "NA")
        subsp = meta_df["亚种"].reindex(y.index)
        spop = subpop_df["Subpop"].reindex(y.index)

        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.6), dpi=dpi, gridspec_kw={"width_ratios": [1.15, 0.95, 1.35]})

        ax1.hist(y.to_numpy(), bins=28, color="#1D4ED8", alpha=0.72, edgecolor="white")
        ax1.axvline(y.mean(), color="#C62828", ls="--", lw=1.35, label="Mean = {:.2f}".format(y.mean()))
        ax1.axvline(y.median(), color="#15803D", ls=":", lw=1.35, label="Median = {:.2f}".format(y.median()))
        ax1.set_xlabel(en_lbl, fontweight="bold", fontsize=8.8)
        ax1.set_ylabel("Accessions", fontweight="bold")
        ax1.set_title("A. Distribution (n={}, H2={})".format(len(y), h2), fontweight="bold", fontsize=9.8)
        ax1.legend(fontsize=8.0, frameon=True)
        ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

        v_ind = y[subsp == "Indica"].to_numpy()
        v_jap = y[subsp == "Japonica"].to_numpy()
        bp2 = ax2.boxplot([v_ind, v_jap], positions=[0, 1], widths=0.48, patch_artist=True, showfliers=False,
                          medianprops=dict(color="black", lw=1.4))
        for pt, col, arr, xp in zip(bp2["boxes"], ["#64B5F6", "#EF9A9A"], [v_ind, v_jap], [0, 1]):
            pt.set_facecolor(col); pt.set_alpha(0.78)
            ax2.scatter(rng.normal(xp, 0.06, len(arr)), arr, s=6, color="#263238", alpha=0.32, rasterized=True)
        _, pv_ij = stats.mannwhitneyu(v_ind, v_jap, alternative="two-sided") if (len(v_ind) > 1 and len(v_jap) > 1) else (0, 1.0)
        ax2.set_xticks([0, 1])
        ax2.set_xticklabels([
            "Indica\n(n={}, med={:.2f})".format(len(v_ind), np.median(v_ind) if len(v_ind) else 0),
            "Japonica\n(n={}, med={:.2f})".format(len(v_jap), np.median(v_jap) if len(v_jap) else 0),
        ], fontweight="bold", fontsize=8.2)
        ax2.set_ylabel(en_lbl, fontweight="bold", fontsize=8.6)
        ax2.set_title("B. Subspecies (MW P = {})".format(fmt_p(pv_ij)), fontweight="bold", fontsize=9.8)
        ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

        sp_names = sorted([s for s in spop.dropna().unique() if s != "Admixed"]) + (["Admixed"] if "Admixed" in spop.values else [])
        sp_arrays = [y[spop == s].to_numpy() for s in sp_names if len(y[spop == s]) >= 3]
        sp_valid = [s for s in sp_names if len(y[spop == s]) >= 3]
        palette = ["#42A5F5", "#26A69A", "#66BB6A", "#FFA726", "#AB47BC", "#EC407A", "#8D6E63", "#B0BEC5"]
        if sp_arrays:
            bp3 = ax3.boxplot(sp_arrays, positions=list(range(len(sp_arrays))), widths=0.52, patch_artist=True,
                              showfliers=False, medianprops=dict(color="black", lw=1.3))
            for idx_s, (pt, arr) in enumerate(zip(bp3["boxes"], sp_arrays)):
                pt.set_facecolor(palette[idx_s % len(palette)]); pt.set_alpha(0.76)
                ax3.scatter(rng.normal(idx_s, 0.06, len(arr)), arr, s=5, color="#263238", alpha=0.30, rasterized=True)
            _, kw_p = stats.kruskal(*sp_arrays) if len(sp_arrays) >= 2 else (0, 1.0)
            ax3.set_xticks(list(range(len(sp_valid))))
            ax3.set_xticklabels(["{}\n(n={})".format(s, len(a)) for s, a in zip(sp_valid, sp_arrays)],
                                fontweight="bold", fontsize=7.4, rotation=15)
            ax3.set_title("C. ADMIXTURE Subpopulations (KW P = {})".format(fmt_p(kw_p)), fontweight="bold", fontsize=9.8)
        ax3.set_ylabel(en_lbl, fontweight="bold", fontsize=8.6)
        ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False)

        fig.suptitle("{} — {}".format(tr, en_lbl), fontsize=12.0, fontweight="bold", y=0.98)
        plt.tight_layout(rect=[0, 0, 1, 0.93])
        save_fig_formats(fig, pdir / "Fig1_{}_Phenotype_Subpop".format(tr), formats, dpi=dpi)
        plt.close(fig)
    print("[PlotPipeline] Module 1 (phenotype) completed for {} trait(s).".format(len(selected_traits)))


# ==============================================================================
# MODULE 2 & 3: SINGLE-TRAIT TIERED MANHATTANS & MULTI-TRAIT COMBINED GRID
# ==============================================================================
def _load_and_overlay_worker(args):
    tr, gwas_path_str, lam_str, tr_qtls, selected_tiers, show_interchr_ld, known_by_chr, tr_cat, match_cat = args
    df_g = read_gwas_fast(gwas_path_str)
    tcode, peaks = prepare_trait_qtl_overlay(
        df_g, tr_qtls, selected_tiers, show_interchr_ld, known_by_chr,
        trait_category=tr_cat, match_category=match_cat,
    )
    return tr, lam_str, df_g, tcode, peaks


def run_modules_manhattan_and_grid(
    selected_traits, ov_map, primary_model, qtls_by_trait, selected_tiers, show_interchr_ld,
    known_by_chr, match_category, pipe, bonf_y, peff_y, out_dir, do_manhattan, do_grid,
    show_labels, show_known, max_labels, tier_label_mins, label_style, y_break_cfg,
    pin_labels, grid_cols, formats, dpi, threads
):
    tasks = []
    for tr in selected_traits:
        gp = pipe / "output/Stage04_SingleLocus_LMM/std/{}.{}.gwas.tsv".format(primary_model, tr)
        if not gp.is_file():
            print("[WARN] GWAS file missing, skipping:", gp)
            continue
        lam = read_lambda_gc(pipe, primary_model, tr)
        tr_cat = ov_map.get(tr, {}).get("生物学分类", "")
        tasks.append((tr, str(gp), lam, qtls_by_trait.get(tr, []), selected_tiers, show_interchr_ld, known_by_chr, tr_cat, match_category))

    workers = max(1, min(threads, len(tasks), 8))
    if workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            loaded = list(ex.map(_load_and_overlay_worker, tasks))
    else:
        loaded = [_load_and_overlay_worker(t) for t in tasks]

    all_peak_rows = []
    mlabel = MODEL_LABELS.get(primary_model, primary_model)
    tiers_tag = "T" + "".join(str(t) for t in sorted(selected_tiers))

    if do_manhattan:
        mdir = out_dir / "02_Single_Trait_Manhattans"
        mdir.mkdir(parents=True, exist_ok=True)
        for tr, lam, df_g, tcode, peaks in loaded:
            all_peak_rows.extend(peaks)
            extra_bottom = 0.65 if label_style == "number" else 0.0
            fig, ax = plt.subplots(figsize=(14.8, 5.25 + extra_bottom), dpi=dpi)
            fig.subplots_adjust(left=0.06, right=0.985, top=0.90, bottom=0.11 + (0.09 if label_style == "number" else 0.0))
            by_key, num_keys, broke_y = draw_tiered_manhattan_on_ax(
                ax, df_g, tcode, peaks, bonf_y, peff_y,
                selected_tiers=selected_tiers, show_interchr_ld=show_interchr_ld,
                show_labels=show_labels, show_known=show_known, max_labels=max_labels,
                tier_label_mins=tier_label_mins, label_style=label_style,
                y_break_cfg=y_break_cfg, pin_labels=pin_labels, compact=False,
                draw_local_legend=True,
            )
            ax.set_ylabel(r"$-\log_{10}(P)$ (" + mlabel + ")", fontweight="bold", fontsize=9.5)
            en_lbl = TRAIT_EN_META.get(tr, tr)
            brk_note = " | Broken Y (//)" if broke_y else ""
            ax.set_title(
                "{} [{}] — {} | Active Tiers: {} (lambda_GC = {}){}".format(
                    tr, en_lbl, mlabel, ", ".join("Tier {}".format(t) for t in sorted(selected_tiers)), lam, brk_note
                ),
                fontsize=10.8, fontweight="bold", pad=10,
            )
            if label_style == "number" and num_keys:
                key_line = "   |   ".join("{}. {}".format(i, d) for i, d, _ in num_keys)
                fig.text(0.5, 0.025, key_line, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1E293B",
                         bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.7))
            save_fig_formats(fig, mdir / "{}_{}_{}_Manhattan".format(tr, primary_model, tiers_tag), formats, dpi=dpi)
            plt.close(fig)
            if peaks:
                pd.DataFrame(peaks).to_csv(mdir / "{}_{}_Plotted_QTL_Peaks.tsv".format(tr, primary_model), sep="\t", index=False)
        print("[PlotPipeline] Module 2 (manhattan) completed for {} trait(s).".format(len(loaded)))
    else:
        for _, _, _, _, peaks in loaded:
            all_peak_rows.extend(peaks)

    if do_grid and len(loaded) >= 1:
        gdir = out_dir / "03_Multi_Trait_Combined_Grid"
        gdir.mkdir(parents=True, exist_ok=True)
        n_tr = len(loaded)
        ncols = int(grid_cols) if (grid_cols and int(grid_cols) > 0) else (1 if n_tr <= 5 else (2 if n_tr <= 14 else 4))
        nrows = int(math.ceil(n_tr / float(ncols)))

        panel_w = 14.4 if ncols == 1 else (8.6 if ncols == 2 else 6.0)
        panel_h = 3.45 if ncols == 1 else 3.05
        fig_h = max(5.2, nrows * panel_h + 1.55)
        fig, axes = plt.subplots(nrows, ncols, figsize=(panel_w * ncols, fig_h), dpi=dpi, squeeze=False)
        top_rect = max(0.84, 1.0 - (1.10 / fig_h))
        fig.subplots_adjust(left=0.055 if ncols == 1 else 0.045, right=0.985, top=top_rect, bottom=0.045, hspace=0.34, wspace=0.16)

        for idx_p, (tr, lam, df_g, tcode, peaks) in enumerate(loaded):
            r_i, c_i = divmod(idx_p, ncols)
            ax = axes[r_i][c_i]
            by_key, _, broke_y = draw_tiered_manhattan_on_ax(
                ax, df_g, tcode, peaks, bonf_y, peff_y,
                selected_tiers=selected_tiers, show_interchr_ld=show_interchr_ld,
                show_labels=show_labels, show_known=show_known,
                max_labels=min(max_labels, 7 if ncols == 1 else 4),
                tier_label_mins=tier_label_mins, label_style=label_style,
                y_break_cfg=y_break_cfg, pin_labels=pin_labels,
                compact=(ncols >= 2), draw_local_legend=False,
            )
            cnt_summary = " | ".join(
                "T{}={}".format(t, len(by_key.get("Tier {}".format(t), []))) for t in sorted(selected_tiers)
            )
            brk_tag = ", // Y" if broke_y else ""
            ax.set_ylabel(r"$-\log_{10}(P)$", fontweight="bold", fontsize=8.5)
            ax.set_title(
                "{}. {} [{}] ({}, lambda={}{})".format(
                    chr(65 + idx_p) if n_tr <= 26 else idx_p + 1,
                    tr, TRAIT_EN_META.get(tr, tr), cnt_summary, lam, brk_tag
                ),
                fontsize=9.4 if ncols <= 2 else 8.2, fontweight="bold", loc="left", pad=5,
            )

        for idx_empty in range(n_tr, nrows * ncols):
            r_i, c_i = divmod(idx_empty, ncols)
            axes[r_i][c_i].axis("off")

        master_handles = make_tier_legend_handles(selected_tiers, show_interchr_ld, bonf_y=bonf_y, peff_y=peff_y, counts_by_key=None)
        fig.suptitle(
            "Combined {}-Trait Manhattan Panel ({} | Highlighted: {})".format(
                n_tr, mlabel, ", ".join("Tier {}".format(t) for t in sorted(selected_tiers))
            ),
            fontsize=12.6, fontweight="bold", y=0.992,
        )
        fig.legend(
            handles=master_handles, loc="upper center", bbox_to_anchor=(0.5, 0.968),
            ncol=min(len(master_handles), 6), fontsize=8.4, frameon=True, facecolor="white",
        )
        save_fig_formats(
            fig, gdir / "Combined_{}Traits_{}_{}_Grid".format(n_tr, primary_model, tiers_tag),
            formats, dpi=min(dpi, 300 if n_tr <= 16 else 220),
        )
        plt.close(fig)
        print("[PlotPipeline] Module 3 (grid) completed ({}x{} layout).".format(nrows, ncols))

    return all_peak_rows


# ==============================================================================
# MODULE 4: 4-LMM MODEL COMPARISON MANHATTAN
# ==============================================================================
def run_module_model_compare(
    selected_traits, ov_map, compare_models, qtls_by_trait, selected_tiers, show_interchr_ld,
    known_by_chr, match_category, pipe, bonf_y, peff_y, out_dir, show_labels, show_known,
    max_labels, tier_label_mins, label_style, y_break_cfg, pin_labels, formats, dpi, threads
):
    cdir = out_dir / "04_Four_LMM_Model_Comparison"
    cdir.mkdir(parents=True, exist_ok=True)
    tiers_tag = "T" + "".join(str(t) for t in sorted(selected_tiers))

    for tr in selected_traits:
        tr_qtls = qtls_by_trait.get(tr, [])
        tr_cat = ov_map.get(tr, {}).get("生物学分类", "")
        m_tasks = []
        for m in compare_models:
            gp = pipe / "output/Stage04_SingleLocus_LMM/std/{}.{}.gwas.tsv".format(m, tr)
            if gp.is_file():
                m_tasks.append((m, str(gp), read_lambda_gc(pipe, m, tr), tr_qtls, selected_tiers, show_interchr_ld, known_by_chr, tr_cat, match_category))
        if not m_tasks:
            continue
        with ProcessPoolExecutor(max_workers=min(threads, len(m_tasks))) as ex:
            m_loaded = list(ex.map(_load_and_overlay_worker, m_tasks))

        nm = len(m_loaded)
        fig_h = 3.25 * nm + 1.45
        fig, axes = plt.subplots(nm, 1, figsize=(14.6, fig_h), dpi=dpi, squeeze=False)
        fig.subplots_adjust(left=0.055, right=0.985, top=1.0 - (1.08 / fig_h), bottom=0.045, hspace=0.34)
        for idx_m, (m_code, lam, df_g, tcode, peaks) in enumerate(m_loaded):
            ax = axes[idx_m][0]
            _, _, broke_y = draw_tiered_manhattan_on_ax(
                ax, df_g, tcode, peaks, bonf_y, peff_y,
                selected_tiers=selected_tiers, show_interchr_ld=show_interchr_ld,
                show_labels=(show_labels and idx_m == 0),
                show_known=show_known, max_labels=min(max_labels, 8),
                tier_label_mins=tier_label_mins, label_style=label_style,
                y_break_cfg=y_break_cfg, pin_labels=pin_labels,
                compact=False, draw_local_legend=False,
            )
            ax.set_ylabel(r"$-\log_{10}(P)$", fontweight="bold", fontsize=8.8)
            brk_tag = ", // Y" if broke_y else ""
            ax.set_title(
                "{}. {} (lambda_GC = {}{})".format(chr(65 + idx_m), MODEL_LABELS.get(m_code, m_code), lam, brk_tag),
                fontsize=9.8, fontweight="bold", loc="left", pad=4,
            )

        handles = make_tier_legend_handles(selected_tiers, show_interchr_ld, bonf_y=bonf_y, peff_y=peff_y, counts_by_key=None)
        fig.suptitle(
            "{} [{}] — {}-Model Single-Locus LMM Comparison ({})".format(
                tr, TRAIT_EN_META.get(tr, tr), nm, ", ".join("Tier {}".format(t) for t in sorted(selected_tiers))
            ),
            fontsize=12.2, fontweight="bold", y=0.99,
        )
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.962),
                   ncol=min(len(handles), 6), fontsize=8.2, frameon=True, facecolor="white")
        save_fig_formats(fig, cdir / "{}_{}LMM_Comparison_{}".format(tr, nm, tiers_tag), formats, dpi=dpi)
        plt.close(fig)
    print("[PlotPipeline] Module 4 (model_compare) completed for {} trait(s).".format(len(selected_traits)))


# ==============================================================================
# MODULE 5: LOCUS DEEP-DIVE (LOCUSZOOM + EXON MODELS + SUBPOP BOXPLOT + EXCEL)
# ==============================================================================
def scan_gff_region_genes(gff_path, c, lo_bp, hi_bp, lead_bp, known_by_msu):
    genes, m2g, exons = {}, {}, defaultdict(list)
    chr_tag = "Chr{}".format(c)
    with open(str(gff_path), encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.startswith(chr_tag + "\t"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            s, e = int(p[3]), int(p[4])
            if e < lo_bp or s > hi_bp:
                continue
            ft, st, attr = p[2], p[6], p[8]
            ad = dict(kv.split("=", 1) for kv in attr.split(";") if "=" in kv)
            if ft == "gene":
                gid = ad.get("ID", "")
                note = ad.get("Note", "").replace("%20", " ").replace("%2C", ",").replace("%3B", ";")
                d = 0 if (s <= lead_bp <= e) else min(abs(lead_bp - s), abs(lead_bp - e))
                is_te = any(k.lower() in note.lower() for k in TE_KEYWORDS)
                kn = known_by_msu.get(gid, {})
                genes[gid] = {
                    "Gene_ID": gid, "CHR": c, "Start": s, "End": e, "Strand": st,
                    "Dist_to_Lead_kb": round(d / 1000.0, 2), "Is_TE": is_te,
                    "Known_Symbol": kn.get("symbol", ""), "MSU7_Annotation": note,
                }
            elif ft == "mRNA" and ad.get("Parent") in genes:
                par, mid = ad["Parent"], ad["ID"]
                if par not in m2g.values() or mid.endswith(".1"):
                    m2g[mid] = par
            elif ft == "exon" and ad.get("Parent") in m2g:
                exons[ad["Parent"]].append((s, e))

    for gid, inf in genes.items():
        mids = sorted([m for m, g in m2g.items() if g == gid], key=lambda m: (0 if m.endswith(".1") else 1, m))
        inf["exons"] = sorted(exons[mids[0]]) if mids else [(inf["Start"], inf["End"])]
    return sorted(genes.values(), key=lambda x: x["Dist_to_Lead_kb"])


def parse_custom_loci_specs(raw_loci, default_traits, default_win_kb):
    specs = []
    if not raw_loci:
        return specs
    items = [s.strip() for s in raw_loci.split(",") if s.strip()] if isinstance(raw_loci, str) else list(raw_loci)
    for it in items:
        if isinstance(it, dict):
            tr_list = [it["trait"]] if it.get("trait") else list(default_traits)
            c = int(re.search(r"(\d+)", str(it["chr"])).group(1))
            pos = int(float(it["pos"]))
            wkb = int(it.get("window_kb", default_win_kb))
            lbl = str(it.get("label", "Custom"))
            for tr in tr_list:
                specs.append({"trait": tr, "chr": c, "center_bp": pos, "window_kb": wkb, "tier_badge": lbl})
        else:
            parts = [p.strip() for p in str(it).split(":") if p.strip()]
            if len(parts) >= 3 and not re.match(r"^(chr)?\d+$", parts[0], re.I):
                tr_list = [parts[0]]
                c = int(re.search(r"(\d+)", parts[1]).group(1))
                pos = int(float(parts[2]))
                wkb = int(parts[3]) if len(parts) >= 4 else default_win_kb
            elif len(parts) >= 2:
                tr_list = list(default_traits)
                c = int(re.search(r"(\d+)", parts[0]).group(1))
                pos = int(float(parts[1]))
                wkb = int(parts[2]) if len(parts) >= 3 else default_win_kb
            else:
                raise ValueError("Invalid custom locus '{}'. Expected 'Trait:Chr6:2530355[:WindowKb]'.".format(it))
            for tr in tr_list:
                specs.append({"trait": tr, "chr": c, "center_bp": pos, "window_kb": wkb, "tier_badge": "Custom_Locus"})
    return specs


def build_one_locus_pack(
    spec, pipe, primary_model, plink_bin, bfile, gff_path, known_by_msu,
    phe_df, meta_df, subpop_df, bonf_y, peff_y, ldir, formats, dpi
):
    tr, c, center_bp, wkb = spec["trait"], int(spec["chr"]), int(spec["center_bp"]), int(spec["window_kb"])
    badge = spec.get("tier_badge", "QTL")
    win_lo = max(1, center_bp - wkb * 1000)
    win_hi = min(MSU7_LEN[c], center_bp + wkb * 1000)

    gpath = pipe / "output/Stage04_SingleLocus_LMM/std/{}.{}.gwas.tsv".format(primary_model, tr)
    if not gpath.is_file() or tr not in phe_df.columns:
        return
    df_g = read_gwas_fast(gpath)
    reg = df_g[(df_g["CHR"] == c) & (df_g["BP"] >= win_lo) & (df_g["BP"] <= win_hi)].copy()
    if reg.empty:
        return

    core = reg[(reg["BP"] >= center_bp - 50000) & (reg["BP"] <= center_bp + 50000)]
    best_row = core.loc[core["MLOGP"].idxmax()] if not core.empty else reg.loc[reg["MLOGP"].idxmax()]
    lead_snp = str(best_row["SNP"])
    lead_bp = int(best_row["BP"])
    lead_mlogp = float(best_row["MLOGP"])

    tag_clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", badge).strip("_")
    pdir = ldir / "{}_Chr{}_{:.2f}Mb_{}".format(tr, c, lead_bp / 1e6, tag_clean)
    pdir.mkdir(parents=True, exist_ok=True)
    tmp = pdir / "_tmp_plink"
    tmp.mkdir(exist_ok=True)

    subprocess.run([
        plink_bin, "--bfile", str(bfile), "--chr", str(c),
        "--from-bp", str(win_lo), "--to-bp", str(win_hi),
        "--r2", "--ld-snp", lead_snp, "--ld-window-kb", str(wkb * 2 + 50),
        "--ld-window", "99999", "--ld-window-r2", "0",
        "--silent", "--out", str(tmp / "ld"),
    ], check=False)
    r2_map = {lead_snp: 1.0}
    if (tmp / "ld.ld").is_file():
        for ln in (tmp / "ld.ld").read_text().splitlines()[1:]:
            ps = ln.split()
            if len(ps) >= 7:
                r2_map[ps[5]] = float(ps[6])

    (tmp / "lead.txt").write_text(lead_snp + "\n")
    subprocess.run([
        plink_bin, "--bfile", str(bfile), "--extract", str(tmp / "lead.txt"),
        "--recode", "A", "--silent", "--out", str(tmp / "g"),
    ], check=True)
    raw = pd.read_csv(str(tmp / "g.raw"), sep=r"\s+").set_index("IID")
    gcol = raw.columns[5]
    al_min = gcol.rsplit("_", 1)[1].strip()
    a1, a2 = al_min, "Ref"
    with (Path(str(bfile) + ".bim")).open() as fh:
        for ln in fh:
            ps = ln.rstrip("\n").split("\t")
            if ps[1] == lead_snp:
                a1, a2 = ps[4].strip(), ps[5].strip()
                break
    al_maj = a2 if al_min == a1 else a1

    local_genes = scan_gff_region_genes(gff_path, c, max(1, lead_bp - 50000), lead_bp + 50000, lead_bp, known_by_msu)
    non_te = [g for g in local_genes if not g["Is_TE"]][:3]
    if not non_te and local_genes:
        non_te = local_genes[:2]
    top_ids = {g["Gene_ID"] for g in non_te}
    for g in local_genes:
        g["Role"] = "Nearest_Candidate" if g["Gene_ID"] in top_ids else ("TE_or_Repeat" if g["Is_TE"] else "Nearby_50kb")

    fig = plt.figure(figsize=(13.2, 9.8), dpi=dpi)
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1.28, 2.1], hspace=0.46, wspace=0.28)
    mlabel = MODEL_LABELS.get(primary_model, primary_model)
    en_lbl = TRAIT_EN_META.get(tr, tr)
    rng = np.random.default_rng(2026)

    ax1 = fig.add_subplot(gs[0, :])
    la_bp = reg["BP"].to_numpy() / 1e6
    la_p = reg["MLOGP"].to_numpy()
    la_r2 = np.array([r2_map.get(s, 0.0) for s in reg["SNP"].to_numpy()])
    for mask, col, sz, lbl, zo in [
        (la_r2 < 0.2, "#90A4AE", 10, "r2 < 0.2", 2),
        ((la_r2 >= 0.2) & (la_r2 < 0.4), "#4FC3F7", 16, "0.2 - 0.4", 3),
        ((la_r2 >= 0.4) & (la_r2 < 0.6), "#66BB6A", 22, "0.4 - 0.6", 4),
        ((la_r2 >= 0.6) & (la_r2 < 0.8), "#FFA726", 30, "0.6 - 0.8", 5),
        (la_r2 >= 0.8, "#D32F2F", 38, "r2 >= 0.8", 6),
    ]:
        if np.any(mask):
            ax1.scatter(la_bp[mask], la_p[mask], s=sz, c=col, alpha=0.88 if zo >= 4 else 0.6,
                        edgecolor="white" if zo >= 5 else "none", lw=0.3, zorder=zo, label=lbl)
    ax1.scatter([lead_bp / 1e6], [lead_mlogp], s=120, marker="D", color="#6A1B9A",
                edgecolor="white", lw=0.8, zorder=9, label="Lead {} ({:.2f})".format(lead_snp, lead_mlogp))
    ax1.axhline(bonf_y, color="#C62828", ls="--", lw=0.9)
    ax1.axhline(peff_y, color="#546E7A", ls=":", lw=0.85)
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, max(bonf_y + 1.0, lead_mlogp * 1.18))
    ax1.set_ylabel(r"$-\log_{10}(P)$ (" + mlabel + ")", fontweight="bold")
    ax1.set_xlabel("Chr{} Position (Mb) | {} [+/-{} kb]".format(c, badge, wkb), fontweight="bold")
    ax1.set_title("A. Regional LocusZoom & LD r2 Around Lead SNP {}".format(lead_snp), fontsize=10.8, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.6, ncol=2, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    ax2 = fig.add_subplot(gs[1, :])
    gcols = ["#1565C0", "#00897B", "#2E7D32"]
    sorted_g = sorted(non_te, key=lambda x: x["Start"])
    raw_lo = min([lead_bp] + [g["Start"] for g in sorted_g])
    raw_hi = max([lead_bp] + [g["End"] for g in sorted_g])
    gpad = max(3500, int(0.24 * max(8000, raw_hi - raw_lo)))
    xmin_g, xmax_g = raw_lo - gpad, raw_hi + gpad
    for gi, gd in enumerate(sorted_g):
        col = gcols[gi % len(gcols)]
        ax2.plot([gd["Start"] / 1e3, gd["End"] / 1e3], [0.55, 0.55], color=col, lw=2.2, zorder=2)
        for es, ee in gd["exons"]:
            ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.38), max(0.08, (ee - es) / 1e3), 0.34,
                                             facecolor=col, edgecolor="#0F172A", lw=0.5, alpha=0.88, zorder=3))
        mid_kb = (gd["Start"] + gd["End"]) / 2000.0
        sym_part = "{} / ".format(gd["Known_Symbol"]) if gd["Known_Symbol"] else ""
        short_note = ascii_clean_symbol(gd["MSU7_Annotation"].split(",")[0], max_len=28) if not gd["Known_Symbol"] else ""
        glbl = "{}{}\n(dist={}kb{})".format(sym_part, gd["Gene_ID"], gd["Dist_to_Lead_kb"],
                                            ", " + short_note if short_note else "")
        if len(sorted_g) == 3:
            if gi == 0:
                ax2.annotate(glbl, xy=(mid_kb, 0.36), xytext=(mid_kb - gpad * 0.22 / 1e3, 0.04),
                             ha="right", va="center", fontsize=7.3, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
            elif gi == 1:
                ax2.annotate(glbl, xy=(mid_kb, 0.74), xytext=(mid_kb, 1.05),
                             ha="center", va="center", fontsize=7.3, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
            else:
                ax2.annotate(glbl, xy=(mid_kb, 0.36), xytext=(mid_kb + gpad * 0.22 / 1e3, 0.04),
                             ha="left", va="center", fontsize=7.3, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
        else:
            yl = 0.05 if gi % 2 == 0 else 1.05
            ax2.text(mid_kb, yl, glbl, ha="center", va="center", fontsize=7.5, fontweight="bold", color=col)

    ax2.scatter([lead_bp / 1e3], [0.55], s=95, marker="D", color="#6A1B9A", edgecolor="white", lw=0.7, zorder=8)
    ax2.text(lead_bp / 1e3, 1.35, "Lead {}".format(lead_snp), ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#4A148C")
    ax2.set_xlim(xmin_g / 1e3, xmax_g / 1e3); ax2.set_ylim(-0.22, 1.62); ax2.set_yticks([])
    ax2.set_xlabel("Chr{} Coordinates (kb)".format(c), fontweight="bold")
    ax2.set_title("B. Nearest Non-Transposon MSU7 Candidate Gene Models", fontsize=10.2, fontweight="bold")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.spines["left"].set_visible(False)

    df_v = pd.DataFrame({
        "g": raw[gcol],
        "y": phe_df[tr].reindex(raw.index),
        "subsp": meta_df["亚种"].reindex(raw.index),
        "subpop": subpop_df["Subpop"].reindex(raw.index),
    }).dropna(subset=["g", "y"])
    gt0, gt2 = "{}/{}".format(al_maj, al_maj), "{}/{}".format(al_min, al_min)

    ax3 = fig.add_subplot(gs[2, 0])
    d0, d2 = df_v[df_v["g"] == 0]["y"].to_numpy(), df_v[df_v["g"] == 2]["y"].to_numpy()
    if len(d0) >= 1 and len(d2) >= 1:
        bp3 = ax3.boxplot([d0, d2], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False,
                          medianprops=dict(color="black", lw=1.5))
        for pt, col, arr, xp in zip(bp3["boxes"], ["#90A4AE", "#1E88E5"], [d0, d2], [0, 1]):
            pt.set_facecolor(col); pt.set_alpha(0.76)
            ax3.scatter(rng.normal(xp, 0.07, len(arr)), arr, s=7, color="#263238", alpha=0.34, rasterized=True)
        _, pv_all = stats.mannwhitneyu(d0, d2, alternative="two-sided") if (len(d0) > 1 and len(d2) > 1) else (0, 1.0)
        ax3.set_xticks([0, 1])
        tag0, tag2 = ("Major", "Minor") if len(d0) >= len(d2) else ("Minor", "Major")
        ax3.set_xticklabels([
            "{} {}\n(n={}, mean={:.2f})".format(tag0, gt0, len(d0), np.mean(d0)),
            "{} {}\n(n={}, mean={:.2f})".format(tag2, gt2, len(d2), np.mean(d2)),
        ], fontweight="bold", fontsize=8.3)
        ax3.set_title("C. Whole-Panel Allelic Effect (MW P = {})".format(fmt_p(pv_all)), fontsize=9.6, fontweight="bold")
    ax3.set_ylabel(en_lbl, fontweight="bold", fontsize=8.5)
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False)

    ax4 = fig.add_subplot(gs[2, 1])
    sub_groups = []
    for sp_nm in ("Indica", "Japonica"):
        sub_df = df_v[df_v["subsp"] == sp_nm]
        v0, v2 = sub_df[sub_df["g"] == 0]["y"].to_numpy(), sub_df[sub_df["g"] == 2]["y"].to_numpy()
        if len(v0) >= 4 and len(v2) >= 4:
            sub_groups.append((sp_nm, v0, v2))
    best_cl = None
    for cl, grp in df_v.groupby("subpop"):
        if cl == "Admixed":
            continue
        c0, c2 = grp[grp["g"] == 0]["y"].to_numpy(), grp[grp["g"] == 2]["y"].to_numpy()
        if len(c0) >= 4 and len(c2) >= 4 and (best_cl is None or len(c0) + len(c2) > best_cl[3]):
            best_cl = (cl, c0, c2, len(c0) + len(c2))
    if best_cl:
        sub_groups.append((best_cl[0], best_cl[1], best_cl[2]))

    if sub_groups:
        pos4, dat4, col4, xtk4, xlb4, ptx4 = [], [], [], [], [], []
        xc, ymax4, ymin4 = 1.0, float(df_v["y"].max()), float(df_v["y"].min())
        for slbl, v0, v2 in sub_groups:
            pos4.extend([xc, xc + 0.68]); dat4.extend([v0, v2]); col4.extend(["#90A4AE", "#2E7D32"])
            xtk4.append(xc + 0.34)
            xlb4.append("{}\n{}:{:.2f}(n={})\n{}:{:.2f}(n={})".format(slbl, gt0, np.mean(v0), len(v0), gt2, np.mean(v2), len(v2)))
            _, pvs = stats.mannwhitneyu(v0, v2, alternative="two-sided")
            ptx4.append((xc + 0.34, "P={}".format(fmt_p(pvs))))
            xc += 2.15
        bp4 = ax4.boxplot(dat4, positions=pos4, widths=0.48, patch_artist=True, showfliers=False,
                          medianprops=dict(color="black", lw=1.4))
        for pt, col, arr, xp in zip(bp4["boxes"], col4, dat4, pos4):
            pt.set_facecolor(col); pt.set_alpha(0.74)
            ax4.scatter(rng.normal(xp, 0.06, len(arr)), arr, s=6, color="#263238", alpha=0.34, rasterized=True)
        span4 = max(1e-3, ymax4 - ymin4)
        for xp, pt_s in ptx4:
            ax4.text(xp, ymax4 + 0.04 * span4, pt_s, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1B365D")
        ax4.set_ylim(ymin4 - 0.08 * span4, ymax4 + 0.20 * span4)
        ax4.set_xticks(xtk4); ax4.set_xticklabels(xlb4, fontsize=7.2, fontweight="bold")
    else:
        ax4.text(0.5, 0.5, "Allele fixed within single subspecies\n(MAF driven by subspecies divergence)",
                 ha="center", va="center", transform=ax4.transAxes, fontsize=9.5, fontweight="bold", color="#546E7A")
    ax4.set_ylabel(en_lbl, fontweight="bold", fontsize=8.5)
    ax4.set_title("D. Within-Subspecies / Subpop Validation", fontsize=9.4, fontweight="bold")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False)

    fig.suptitle("{} [{}] — Locus Deep-Dive: Chr{}:{:.2f} Mb ({})".format(tr, en_lbl, c, lead_bp / 1e6, badge),
                 fontsize=12.0, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, hspace=0.48, wspace=0.26)
    save_fig_formats(fig, pdir / "Fig_Locus_DeepDive", formats, dpi=dpi)
    plt.close(fig)

    gene_sheet = [{k: v for k, v in g.items() if k != "exons"} for g in local_genes]
    acc = df_v.copy()
    acc["Taxa"] = acc.index
    acc["品种名"] = [meta_df.loc[i, "品种名"] if i in meta_df.index else "" for i in acc.index]
    acc["Z编号"] = [meta_df.loc[i, "Z编号"] if i in meta_df.index else "" for i in acc.index]
    acc["Lead_GT"] = acc["g"].map(lambda v: gt0 if v == 0 else (gt2 if v == 2 else "{}/{}".format(al_maj, al_min)))
    acc["Value"] = acc["y"].round(3)
    hi_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=False).head(15).copy(); hi_s["Group"] = "High_Group"
    lo_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=True).head(15).copy(); lo_s["Group"] = "Low_Group"
    seed_rows = pd.concat([hi_s, lo_s], ignore_index=True)[
        ["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"]
    ].to_dict(orient="records")

    build_styled_xlsx(pdir / "Locus_Genes_and_ExtremeSeeds.xlsx", [
        ("01_Local_Genes_50kb", ["Role", "Gene_ID", "Known_Symbol", "CHR", "Start", "End", "Strand", "Dist_to_Lead_kb", "MSU7_Annotation"], gene_sheet),
        ("02_Extreme_High_Low_Seeds", ["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"], seed_rows),
    ])
    shutil.rmtree(str(tmp), ignore_errors=True)


def run_module_locus(
    selected_traits, auto_top_n, custom_loci_specs, window_kb, all_peak_rows, qtls_by_trait,
    selected_tiers, pipe, primary_model, plink_bin, bfile, gff_path, known_by_msu,
    phe_df, meta_df, subpop_df, bonf_y, peff_y, out_dir, formats, dpi
):
    ldir = out_dir / "05_Locus_DeepDive_Packs"
    ldir.mkdir(parents=True, exist_ok=True)

    targets = []
    seen_keys = set()

    if auto_top_n > 0:
        by_tr_peaks = defaultdict(list)
        for pr in all_peak_rows:
            by_tr_peaks[pr["Trait"]].append(pr)
        prio_ord = {"Tier 1": 0, "Tier 2": 1, "Tier 3": 2, "Tier 3_InterChrLD": 3}

        for tr in selected_traits:
            cands = by_tr_peaks.get(tr, [])
            if not cands:
                tier_set = {"Tier {}".format(t) for t in selected_tiers}
                for q in qtls_by_trait.get(tr, []):
                    if q["Evidence_Tier"] in tier_set:
                        cands.append({
                            "Trait": tr, "QTL_ID": q["QTL_ID"], "Plot_Tier_Key": q["Evidence_Tier"],
                            "QC_Flag": q.get("QC_Flag", "PASS"), "CHR": int(q["CHR"]),
                            "Model_Peak_BP": int(q["Rep_BP"]),
                            "Model_Peak_mlogP": -math.log10(max(float(q.get("Min_P") or 1e-6), 1e-300)),
                        })
            cands_sorted = sorted(
                cands,
                key=lambda r: (0 if r.get("QC_Flag") == "PASS" else 1, prio_ord.get(r["Plot_Tier_Key"], 9), -float(r["Model_Peak_mlogP"]))
            )
            for pr in cands_sorted[:auto_top_n]:
                k = (tr, int(pr["CHR"]), round(int(pr["Model_Peak_BP"]) / 250000))
                if k in seen_keys:
                    continue
                seen_keys.add(k)
                targets.append({
                    "trait": tr, "chr": int(pr["CHR"]), "center_bp": int(pr["Model_Peak_BP"]),
                    "window_kb": window_kb, "tier_badge": pr["Plot_Tier_Key"].replace(" ", ""),
                })

    for sp in custom_loci_specs:
        k = (sp["trait"], int(sp["chr"]), round(int(sp["center_bp"]) / 250000))
        if k not in seen_keys:
            seen_keys.add(k)
            targets.append(sp)

    for sp in targets:
        build_one_locus_pack(
            sp, pipe, primary_model, plink_bin, bfile, gff_path, known_by_msu,
            phe_df, meta_df, subpop_df, bonf_y, peff_y, ldir, formats, dpi,
        )
    print("[PlotPipeline] Module 5 (locus) completed: {} locus deep-dive pack(s).".format(len(targets)))
    return len(targets)


def print_all40_traits_table(overview_rows):
    print("=" * 104)
    print("{:<4} {:<26} {:<10} {:<8} {:<8} {:<8} {}".format("序号", "Trait ID (--traits)", "遗传力H2", "Tier1", "Tier2", "Tier3", "中文性状名"))
    print("-" * 104)
    for r in overview_rows:
        print("{:<4} {:<26} {:<10} {:<8} {:<8} {:<8} {}".format(
            r["序号"], r["Trait"], r["广义遗传力H2"], r["Tier1_QTLs"], r["Tier2_QTLs"], r["Tier3_QTLs"], r["中文性状名"]
        ))
    print("=" * 104)


def main():
    ap = argparse.ArgumentParser(
        description="rice_gwas_946 Self-Service Modular GWAS Visualization Pipeline v2 (YAML + CLI)"
    )
    ap.add_argument("--config", default=str(Path(__file__).resolve().parent / "plot_config.yaml"))
    ap.add_argument("--list-traits", action="store_true", help="List all 40 valid Trait IDs with QTL counts and exit")
    ap.add_argument("--job-name", help="Override output folder name under output/Custom_Plots/<job_name>/")
    ap.add_argument("--out-dir", help="Optional explicit output directory path")
    ap.add_argument("--version", choices=["no_bpea", "with_bpea"])
    ap.add_argument("--traits", help="Comma-separated Trait IDs, index ranges (e.g. '36-39'), or 'ALL'")
    ap.add_argument("--tiers", help="Comma-separated Tiers to highlight, e.g. '1,2,3' or '1,2'")
    ap.add_argument("--hide-interchr-ld", action="store_true", help="Hide WARN_InterChrLD demoted Tier 3 peaks")
    ap.add_argument("--model", help="Primary LMM model: gemma_lmm, rmvp_mlm, emmax_cov, emmax")
    ap.add_argument("--plots", help="Comma-separated modules: phenotype,manhattan,grid,model_compare,locus (or 'all')")
    ap.add_argument("--label-style", choices=["compact", "number"], help="Annotation style: compact (2-line) or number (circled IDs)")
    ap.add_argument("--tier-label-mins", help="Independent min -log10(P) for text boxes: 'T1,T2,T3[,InterChrLD]', e.g. '0,4.5,6.0'")
    ap.add_argument("--label-min-mlogp", type=float, help="Shortcut base min -log10(P) for auto text boxes (sets T1=v-0.5, T2=v, T3=v+1.2)")
    ap.add_argument("--max-labels", type=int, help="Max text callout boxes per Manhattan plot (default from config: 10)")
    ap.add_argument("--all-known-genes", action="store_true", help="Disable trait-category filtering for known gene annotations")
    ap.add_argument("--y-break", help="Broken Y-axis for ultra-high peaks: 'auto' (default), a split number (e.g. '12'), or 'off'")
    ap.add_argument("--pin-labels", help="Optional comma-separated QTL IDs or gene symbols to exclusively label")
    ap.add_argument("--grid-cols", type=int, help="Force columns in multi-trait grid")
    ap.add_argument("--auto-top-loci", type=int, help="Auto-generate deep-dive packs for top N QTLs per trait")
    ap.add_argument("--loci", help="Custom loci: 'T1_2018_Beijing:Chr6:2530355,P6_2018_Beijing:Chr6:17615743:150'")
    ap.add_argument("--formats", help="Comma-separated output formats, e.g. 'png,pdf'")
    ap.add_argument("--threads", type=int)
    args = ap.parse_args()

    cfg = {}
    if args.config and Path(args.config).is_file():
        cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8")) or {}

    pipe = Path(cfg.get("pipeline_dir", "/public/home/liuzhongpeng/population_snp/rice_gwas_946"))
    version = args.version or cfg.get("version", "no_bpea")

    ov_path = pipe / "output/Downstream_Integration" / version / "00_All40_Traits_Overview.tsv"
    if not ov_path.is_file():
        ov_path = pipe / "output/Downstream_Integration/no_bpea/00_All40_Traits_Overview.tsv"
    overview_rows = list(csv.DictReader(ov_path.open(encoding="utf-8"), delimiter="\t"))
    ov_map = {r["Trait"]: r for r in overview_rows}

    if args.list_traits:
        print_all40_traits_table(overview_rows)
        return

    job_name = args.job_name or cfg.get("job_name", "custom_gwas_plots")
    out_dir = Path(args.out_dir) if args.out_dir else (pipe / "output/Custom_Plots" / job_name)
    out_dir.mkdir(parents=True, exist_ok=True)

    selected_traits = resolve_selected_traits(args.traits if args.traits else cfg.get("traits", ["QLZ_BLUP", "LK_BLUP"]), overview_rows)

    raw_tiers = args.tiers.split(",") if args.tiers else cfg.get("tiers", [1, 2, 3])
    selected_tiers = sorted({int(str(t).strip().replace("Tier", "")) for t in raw_tiers if str(t).strip()})
    show_interchr_ld = False if args.hide_interchr_ld else bool(cfg.get("show_interchr_ld_tier3", True))

    raw_model = (args.model or cfg.get("primary_model", "gemma_lmm")).strip().lower()
    if raw_model not in MODEL_ALIASES:
        raise ValueError("Unsupported --model '{}'. Choose from: gemma_lmm, rmvp_mlm, emmax_cov, emmax.".format(raw_model))
    primary_model = MODEL_ALIASES[raw_model]
    compare_models = [MODEL_ALIASES[m.strip().lower()] for m in cfg.get("compare_models", ["gemma_lmm", "rmvp_mlm", "emmax_cov", "emmax"]) if m.strip().lower() in MODEL_ALIASES]

    plots_cfg = cfg.get("plots", {})
    all_mods = ("phenotype", "manhattan", "grid", "model_compare", "locus")
    if args.plots:
        ptoks = {p.strip().lower() for p in args.plots.split(",") if p.strip()}
        active_plots = set(all_mods) if "all" in ptoks else {m for m in all_mods if m in ptoks}
    else:
        active_plots = {m for m in all_mods if bool(plots_cfg.get(m, True))}

    ann_cfg = cfg.get("annotations", {})
    show_known = bool(ann_cfg.get("show_known_genes", True))
    match_category = False if args.all_known_genes else bool(ann_cfg.get("match_trait_category", True))
    show_labels = bool(ann_cfg.get("show_qtl_labels", True))
    max_labels = args.max_labels if args.max_labels is not None else int(ann_cfg.get("max_labels_per_plot", 10))
    label_style = args.label_style or str(ann_cfg.get("label_style", "compact"))
    # Resolve independent per-Tier callout thresholds (CLI --tier-label-mins > CLI --label-min-mlogp > YAML)
    base_cfg_min = ann_cfg.get("label_min_mlogp", None)
    t1_min = float(ann_cfg.get("label_min_tier1", max(0.0, float(base_cfg_min) - 0.5) if base_cfg_min is not None else 4.0))
    t2_min = float(ann_cfg.get("label_min_tier2", float(base_cfg_min) if base_cfg_min is not None else 4.8))
    t3_min = float(ann_cfg.get("label_min_tier3", float(base_cfg_min) + 1.2 if base_cfg_min is not None else 6.0))
    tld_min = float(ann_cfg.get("label_min_interchr_ld", 7.0))
    if args.tier_label_mins:
        parts = [float(x.strip()) for x in args.tier_label_mins.split(",") if x.strip()]
        if len(parts) < 3 or len(parts) > 4:
            raise ValueError("--tier-label-mins expects 3 or 4 numbers 'T1,T2,T3[,InterChrLD]', e.g. '0,4.5,6.0'")
        t1_min, t2_min, t3_min = parts[0], parts[1], parts[2]
        if len(parts) == 4:
            tld_min = parts[3]
    elif args.label_min_mlogp is not None:
        v = float(args.label_min_mlogp)
        t1_min, t2_min, t3_min, tld_min = max(0.0, v - 0.5), max(0.0, v), max(0.0, v + 1.2), max(0.0, v + 2.5)
    tier_label_mins = {"Tier 1": t1_min, "Tier 2": t2_min, "Tier 3": t3_min, "Tier 3_InterChrLD": tld_min}
    y_break_cfg = args.y_break if args.y_break is not None else ann_cfg.get("y_break", "auto")
    pin_labels = [p.strip() for p in args.pin_labels.split(",") if p.strip()] if args.pin_labels else ann_cfg.get("pin_labels", [])
    grid_cols = args.grid_cols if args.grid_cols is not None else ann_cfg.get("grid_cols", 0)
    formats = [f.strip() for f in (args.formats.split(",") if args.formats else ann_cfg.get("formats", ["png", "pdf"])) if f.strip()]
    dpi = int(ann_cfg.get("dpi", 300))
    threads = int(args.threads or cfg.get("threads", 8))

    loc_cfg = cfg.get("locus_settings", {})
    auto_top_n = args.auto_top_loci if args.auto_top_loci is not None else int(loc_cfg.get("auto_top_n_per_trait", 1))
    window_kb = int(loc_cfg.get("window_kb", 150))
    custom_loci_specs = parse_custom_loci_specs(args.loci if args.loci else loc_cfg.get("custom_loci", []), selected_traits, window_kb)

    print("=" * 92)
    print("[PlotPipeline v2] Job Name        :", job_name)
    print("[PlotPipeline v2] Output Folder   :", out_dir)
    print("[PlotPipeline v2] Selected Traits :", ", ".join(selected_traits))
    print("[PlotPipeline v2] Highlight Tiers :", ", ".join("Tier {}".format(t) for t in selected_tiers),
          "| InterChrLD:", show_interchr_ld, "| Y-Break:", y_break_cfg)
    print("[PlotPipeline v2] Labels          : style={}, tier_mins=(T1>={}, T2>={}, T3>={}, LD>={}), max={}, trait_matched_known={}".format(
        label_style, t1_min, t2_min, t3_min, tld_min, max_labels, match_category
    ))
    print("=" * 92)

    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text(encoding="utf-8"))
    bonf_y = -math.log10(float(qc["bonf_p"]))
    peff_y = -math.log10(float(qc["p_eff"]))

    qtl_file = pipe / "output/ALL40_Master_QTL_Summary.{}.tsv".format(version)
    if not qtl_file.is_file():
        qtl_file = pipe / "output/ALL40_Master_QTL_Summary.no_bpea.tsv"
    qtls_by_trait = defaultdict(list)
    with qtl_file.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            qtls_by_trait[r["Trait"]].append(r)

    known_by_chr, known_by_msu = load_known_genes_catalog(pipe / "known gene lists-(geneID).xlsx")
    phe_df = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t").set_index("Taxa")
    sample_meta_path = Path(cfg.get(
        "sample_metadata_tsv",
        "/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv",
    ))
    meta_df = pd.read_csv(sample_meta_path, sep="\t").set_index("Taxa")
    subpop_df = pd.read_csv(pipe / "output/Stage03_StructureLD/admixture/sample_subpop.tsv", sep="\t").set_index("Sample")

    if "phenotype" in active_plots:
        run_module_phenotype(selected_traits, ov_map, phe_df, meta_df, subpop_df, out_dir, formats, dpi)

    all_peak_rows = []
    if ("manhattan" in active_plots) or ("grid" in active_plots):
        all_peak_rows = run_modules_manhattan_and_grid(
            selected_traits, ov_map, primary_model, qtls_by_trait, selected_tiers, show_interchr_ld,
            known_by_chr, match_category, pipe, bonf_y, peff_y, out_dir,
            do_manhattan=("manhattan" in active_plots), do_grid=("grid" in active_plots),
            show_labels=show_labels, show_known=show_known, max_labels=max_labels,
            tier_label_mins=tier_label_mins, label_style=label_style, y_break_cfg=y_break_cfg,
            pin_labels=pin_labels, grid_cols=grid_cols, formats=formats, dpi=dpi, threads=threads,
        )

    if "model_compare" in active_plots:
        run_module_model_compare(
            selected_traits, ov_map, compare_models, qtls_by_trait, selected_tiers, show_interchr_ld,
            known_by_chr, match_category, pipe, bonf_y, peff_y, out_dir,
            show_labels=show_labels, show_known=show_known, max_labels=max_labels,
            tier_label_mins=tier_label_mins, label_style=label_style, y_break_cfg=y_break_cfg,
            pin_labels=pin_labels, formats=formats, dpi=dpi, threads=threads,
        )

    n_loci_built = 0
    if "locus" in active_plots:
        plink_bin = cfg.get("plink_bin", "/public/home/liuzhongpeng/software/plink_1.9/plink")
        bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"
        gff_path = Path(cfg.get("gff3_path", "/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3"))
        n_loci_built = run_module_locus(
            selected_traits, auto_top_n, custom_loci_specs, window_kb, all_peak_rows, qtls_by_trait,
            selected_tiers, pipe, primary_model, plink_bin, bfile, gff_path, known_by_msu,
            phe_df, meta_df, subpop_df, bonf_y, peff_y, out_dir, formats, dpi,
        )

    tr_summary_rows = []
    for tr in selected_traits:
        r = ov_map.get(tr, {})
        t_peaks = [p for p in all_peak_rows if p["Trait"] == tr]
        tr_summary_rows.append({
            "序号": r.get("序号", ""), "Trait": tr, "中文性状名": r.get("中文性状名", ""),
            "English_Label": TRAIT_EN_META.get(tr, tr), "广义遗传力H2": r.get("广义遗传力H2", ""),
            "Tier1_QTL数": r.get("Tier1_QTLs", ""), "Tier2_QTL数": r.get("Tier2_QTLs", ""),
            "Tier3_QTL数": r.get("Tier3_QTLs", ""), "本次绘图检出峰数": len(t_peaks),
        })

    sheets = [("01_Selected_Traits_Overview", list(tr_summary_rows[0].keys()), tr_summary_rows)]
    if all_peak_rows:
        pcols = [
            "Trait", "QTL_ID", "Evidence_Tier", "Plot_Tier_Key", "QC_Flag", "CHR", "Start", "End",
            "Model_Peak_SNP", "Model_Peak_BP", "Model_Peak_mlogP", "n_SNPs_1e5",
            "N_CampA", "N_CampB", "Matched_Known_Gene", "All_Known_Genes_50kb", "Top_Prioritized_Genes",
        ]
        sheets.append(("02_Plotted_Tier_QTL_Peaks", pcols, all_peak_rows))
    build_styled_xlsx(out_dir / "00_Selected_Traits_QTL_Summary.xlsx", sheets)

    manifest = [
        "# 自主绘图运行报告 (v2 无碰撞防遮挡引擎) — `{}`\n".format(job_name),
        "- **输出路径**：`{}`".format(out_dir),
        "- **分析版本**：`{}` | **主展示模型**：`{}` ({})".format(version, primary_model, MODEL_LABELS.get(primary_model)),
        "- **所选性状（{} 个）**：`{}`".format(len(selected_traits), ", ".join(selected_traits)),
        "- **高亮 QTL 等级**：`{}`（跨染色体 LD 降级峰：`{}`）".format(
            ", ".join("Tier {}".format(t) for t in selected_tiers), show_interchr_ld
        ),
        "- **标注引擎**：`label_style={}` | `match_trait_category={}` | `tier_label_mins=(T1>={}, T2>={}, T3>={}, LD>={})` | `max_labels={}` | `y_break={}`\n".format(
            label_style, match_category, t1_min, t2_min, t3_min, tld_min, max_labels, y_break_cfg
        ),
    ]
    (out_dir / "00_Run_Manifest.md").write_text("\n".join(manifest), encoding="utf-8")
    print("[PlotPipeline v2] ALL DONE! Deliverables saved to:", out_dir)


if __name__ == "__main__":
    main()
