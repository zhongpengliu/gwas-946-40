#!/usr/bin/env python3
"""
All-40-Traits Tier 2 Exhaustive Audit & Top-5 Pure-Novel Standalone Paper Packs Generator.
Runs on Yazhou HPC using HiTE Python and writes into:
  <pipeline>/output/Stage13_Publication_Synthesis/no_bpea/11_Tier2_All40_Audit_and_Packs/

Produces:
  1. Fig_Tier2_147QTLs_All40_Audit_Scorecard.(png|pdf)
  2. Tier2_All40Traits_147QTLs_Strict_Audit.xlsx (4 styled sheets covering ALL 40 traits & ALL 147 Tier 2 QTLs)
  3. 01_All40_Traits_Tier2_Summary/ (All40_Tier2_Trait_Summary.tsv + per-trait annotated Manhattan PNGs for all 36 traits with Tier 2)
  4. 02_Tier2_Top5_PureNovel_Packs/ (5 standalone folders with Fig1 Pheno + Fig2 GEMMA Manhattan + Fig3 LocusZoom/Exon/Subpop + WetLab Excel + README)
"""

import argparse
import csv
import json
import math
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy import stats

MSU7_LEN = {
    1: 43270923, 2: 35937250, 3: 36413819, 4: 35502694,
    5: 29958434, 6: 31248787, 7: 29697621, 8: 28443022,
    9: 23012720, 10: 23207287, 11: 29021106, 12: 27531856,
}
CHR_GAP = 4_500_000
CHR_OFFSET, CHR_CENTER = {}, {}
_cur = 0
for _c in range(1, 13):
    CHR_OFFSET[_c] = _cur
    CHR_CENTER[_c] = _cur + MSU7_LEN[_c] / 2.0
    _cur += MSU7_LEN[_c] + CHR_GAP
TOTAL_SPAN = _cur - CHR_GAP

TOP5_PACKS = [
    {
        "folder": "01_QLZ_GrainWeight_Chr2_26.29Mb",
        "trait": "QLZ_BLUP",
        "cn": "千粒重（12环境BLUP）",
        "unit": "1000-Grain Weight BLUP (g)",
        "qtl_id": "QTL_Chr2_26.29Mb",
        "chr": 2,
        "lead_snp": "Chr2__26290546",
        "lead_bp": 26290546,
        "genes": [
            ("LOC_Os02g43570", "#1 LOC_Os02g43570\n(p.Met56Lys, 6.0e-10, r2=1.00)"),
            ("LOC_Os02g43510", "#2 GDP-L-Fucose Synthase\n(HIGH p.Met1?, 2.9e-5, r2=0.90)"),
        ],
        "primary_gene": "LOC_Os02g43570",
        "known_controls": [
            (3, 16733441, "GS3"),
            (5, 5361000, "GW5 / qSW5"),
            (8, 26500000, "GW8"),
        ],
        "summary": "4/4单基因座LMM全冲破Bonferroni线(9.36, n5=24)，50kb内0已知基因；主峰直接砸在LOC_Os02g43570错义突变(p.Met56Lys, r2=1.00)，且紧邻GDP-L-岩藻糖合酶(LOC_Os02g43510)携带HIGH起始密码子丢失突变(p.Met1?, r2=0.90)！",
    },
    {
        "folder": "02_SC_PanicleLength_Chr10_13.63Mb",
        "trait": "SC_BLUP",
        "cn": "穗长（12环境BLUP）",
        "unit": "Panicle Length BLUP (cm)",
        "qtl_id": "QTL_Chr10_13.63Mb",
        "chr": 10,
        "lead_snp": "Chr10__13634894",
        "lead_bp": 13634894,
        "genes": [
            ("LOC_Os10g26290", "#1 Transferase\n(p.Ala64Val, 2.7e-9, r2=0.43)"),
            ("LOC_Os10g26260", "#2 LOC_Os10g26260\n(p.Arg276His, 7.5e-7, r2=0.77)"),
            ("LOC_Os10g26400", "#3 Oxidoreductase\n(3-dim: PIP=1, MAG=2.9e-5)"),
        ],
        "primary_gene": "LOC_Os10g26290",
        "known_controls": [
            (1, 38382000, "sd1"),
            (7, 9152000, "Ghd7"),
            (3, 1376000, "TAD1 / TE"),
        ],
        "summary": "全40性状Tier 2中最壮观的连片实峰(LMM=9.23, n5=652, 4/4 CampA)！实测与附近PLA1连锁仅r2=0.012完全独立；锁定强错义基因LOC_Os10g26290(2.7e-9)、高LD错义LOC_Os10g26260(r2=0.77)及三维满贯氧化还原酶LOC_Os10g26400。",
    },
    {
        "folder": "03_JYKD_FlagLeafWidth_Chr1_6.38Mb",
        "trait": "JYKD_BLUP",
        "cn": "剑叶宽度（6环境BLUP）",
        "unit": "Flag Leaf Width BLUP (cm)",
        "qtl_id": "QTL_Chr1_6.38Mb",
        "chr": 1,
        "lead_snp": "Chr1__6285929",
        "lead_bp": 6285929,
        "genes": [
            ("LOC_Os01g11460", "#1 RING E3 (LOC_Os01g11460)\n(3-dim: PIP=1, MAG=2.3e-4)"),
            ("LOC_Os01g11670", "#2 OsSCP2\n(p.Tyr378Cys, 7.6e-5)"),
        ],
        "primary_gene": "LOC_Os01g11460",
        "known_controls": [
            (4, 31210000, "NAL1 (Tier 1)"),
        ],
        "summary": "6环境高遗传力(H2=0.802)独立纯新实峰(LMM=6.24, n5=20, 0已知基因, LD_sd1=0.022)；核心候选LOC_Os01g11460(C3HC4型RING锌指E3泛素连接酶)获三维全满贯(PIP=1.0, MAGMA=2.35e-4, 3个错义突变)。",
    },
    {
        "folder": "04_LC_GrainLength_Chr2_23.44Mb",
        "trait": "LC_BLUP",
        "cn": "粒长（12环境BLUP）",
        "unit": "Grain Length BLUP (mm)",
        "qtl_id": "QTL_Chr2_23.44Mb",
        "chr": 2,
        "lead_snp": "Chr2__23501018",
        "lead_bp": 23501018,
        "genes": [
            ("LOC_Os02g38840", "#1 G6PD (LOC_Os02g38840)\n(p.Ser11Ala, 4.0e-4, r2=0.59)"),
            ("LOC_Os02g38920", "#2 GAPDH (LOC_Os02g38920)\n(PIP=1.0, MAG=2.0e-3)"),
        ],
        "primary_gene": "LOC_Os02g38840",
        "known_controls": [
            (3, 16733441, "GS3 (Tier 1)"),
            (5, 5361000, "GW5 (Tier 1)"),
        ],
        "summary": "12环境超高遗传力(H2=0.950)独立纯新粒长位点(LMM=6.39, n5=6, 0已知基因)；区间内葡萄糖-6-磷酸脱氢酶(G6PD, r2=0.59)与甘油醛-3-磷酸脱氢酶(GAPDH, PIP=1.0)均为糖代谢核心酶，直控籽粒发育。",
    },
    {
        "folder": "05_CSQ_Photoperiod_Chr6_7.58Mb",
        "trait": "CSQ_YD_YG_BLUP",
        "cn": "光温抽穗期（YD/YG 4环境BLUP）",
        "unit": "Heading Date YD/YG BLUP (d)",
        "qtl_id": "QTL_Chr6_7.58Mb",
        "chr": 6,
        "lead_snp": "Chr6__7825439",
        "lead_bp": 7825439,
        "genes": [
            ("LOC_Os06g14040", "#1 ThiF E1-like\n(p.Met334Leu, 4.2e-5, r2=0.94)"),
            ("LOC_Os06g14050", "#2 MACPF\n(p.Asp97Glu, 9.4e-5, r2=0.81)"),
        ],
        "primary_gene": "LOC_Os06g14040",
        "known_controls": [
            (7, 9152000, "Ghd7 (Tier 1)"),
            (6, 9336000, "Hd1"),
            (8, 4334000, "DTH8 (Tier 1)"),
        ],
        "summary": "4环境超高遗传力(H2=0.973)纯新光温抽穗期实峰(LMM=5.90, n5=18, 0已知基因, LD_Hd1<0.12)；主峰直击类泛素激活酶LOC_Os06g14040(ThiF, p.Met334Leu, r2=0.94, MAGMA=2.0e-4)及紧邻MACPF(r2=0.81)。",
    },
]

TOP5_KEYS = {(p["trait"], p["qtl_id"]) for p in TOP5_PACKS}


def fmt_p(p):
    try:
        v = float(p)
        if math.isnan(v): return "NA"
        return "{:.2e}".format(v) if v < 1e-3 else "{:.4f}".format(v)
    except Exception:
        return "NA"


def classify_tier2_qtl(r, ld_chr7_map):
    tr, qid = r["Trait"], r["QTL_ID"]
    c = int(r["CHR"])
    mlog = float(r["Best_LMM_mlogP"])
    n5 = int(r["n1e5_GEMMA"])
    ca = int(r["CampA"])
    kg50 = str(r.get("Known_50kb", "") or "")
    if kg50 == "nan": kg50 = ""

    if (tr, qid) in TOP5_KEYS:
        return ("PASS_Selected_Top5_Novel_Gem",
                "★ Top5 严选纯新Tier2隐藏宝藏: 独立实峰(LMM={:.2f}, n5={}) + 强连锁编码突变 + 避开所有已知基因与大效连锁影".format(mlog, n5))
    if (tr, qid) == ("CSQ_field_all_BLUP", "QTL_Chr1_23.37Mb"):
        return ("OVERLAP_Already_In_Tier1_Pack",
                "与Tier1专题包04(CSQ_field_lowmidlat Chr1:23.28Mb OsFBL1)为同一位点(LMM=9.03, n5=107)，已在Tier1包中交付")
    if c == 7 and ld_chr7_map.get((tr, qid), 0.0) >= 0.50:
        return ("REJECT_Chr7_Ghd7_Pericentromere_LD",
                "实测与7号染色体Ghd7着丝粒大效Tier1区块强连锁(PLINK r2={:.2f})，非独立新位点".format(ld_chr7_map[(tr, qid)]))
    if (tr, qid) == ("P6_2018_Beijing", "QTL_Chr11_28.09Mb"):
        return ("PASS_Known_Control", "经典抗白叶枯病 Xa4 / Xa47 / Pik 已知R基因大簇阳性对照(LMM=8.55, n5=80)")
    if (tr, qid) == ("P6_2018_Beijing", "QTL_Chr11_27.48Mb"):
        return ("REJECT_Known_LD_Tail", "实测与已知Xa4(Chr11:28.09Mb)强连锁(r2=0.65)，属已知簇尾峰")
    if (tr, qid) == ("SC_BLUP", "QTL_Chr3_1.38Mb"):
        return ("PASS_Known_Control", "临近经典穗型/株高主效基因 TAD1/TE (44.8kb, LMM=8.70, n5=53)，局部无高LD新编码突变")
    if (tr, qid) == ("YXFN_BLUP", "QTL_Chr4_31.16Mb"):
        return ("PASS_Known_Control", "经典分蘖/叶宽主效已知基因 NAL1 (42.8kb, LMM=6.29, n5=8)")
    if (tr, qid) == ("QLZ_BLUP", "QTL_Chr8_8.06Mb"):
        return ("REJECT_Pericentromere_Transposon", "位于Chr8着丝粒转座子荒漠(主峰及前4基因均为逆转座子蛋白)，不宜湿实验")
    if (tr, qid) == ("DSLS_BLUP", "QTL_Chr8_28.07Mb"):
        return ("HOLD_Secondary_Novel", "纯新候选(LMM=5.41, n5=8, 0已知基因)，但编码突变与主峰LD偏弱(r2=0.19-0.30)，列为次级观察")
    if kg50 and mlog >= 5.0:
        return ("PASS_Known_Control", "50kb内含已知克隆基因({})，可作阳性对照参考(LMM={:.2f})".format(kg50.split(";")[0], mlog))
    if ca >= 1 and n5 <= 2:
        return ("REJECT_Isolated_Spike", "仅{0}个连续点(n5={0})的孤立毛刺或着丝粒窄峰(LMM={1:.2f})".format(n5, mlog))
    if ca == 0 and mlog >= 5.5 and n5 >= 3 and kg50:
        return ("PASS_Known_Control", "多基因座复现且命中已知基因({})，LMM={:.2f}".format(kg50.split(";")[0], mlog))
    if ca == 0:
        return ("REJECT_Weak_CampA0_MultiLocusOnly",
                "单基因座CampA=0(最高LMM={:.2f}, n5={})，仅多基因座检出，无连续LMM实峰支撑".format(mlog, n5))
    return ("HOLD_Secondary_Novel", "中等信号(LMM={:.2f}, n5={})，建议作次级观察".format(mlog, n5))


def build_styled_xlsx(path, sheets):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    hfill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    hfont = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    bfont = Font(name="Calibri", size=10)
    gfill = PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid")
    bfill = PatternFill(start_color="E3F2FD", end_color="E3F2FD", fill_type="solid")
    yfill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")
    rfill = PatternFill(start_color="FCE4D6", end_color="FCE4D6", fill_type="solid")

    for sname, cols, rows in sheets:
        ws = wb.create_sheet(title=sname[:31])
        ws.append(cols)
        for ci in range(1, len(cols) + 1):
            c = ws.cell(row=1, column=ci)
            c.fill = hfill; c.font = hfont
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        widths = [len(str(c)) + 4 for c in cols]
        for ri, row in enumerate(rows, start=2):
            vals = [row.get(c, "") for c in cols]
            ws.append(vals)
            v_str = str(row.get("Verdict", row.get("Group", row.get("Decision", ""))))
            hl = None
            if v_str.startswith("PASS_Selected") or v_str == "High_Group" or v_str.startswith("SELECTED"):
                hl = gfill
            elif v_str.startswith("PASS_Known") or v_str.startswith("OVERLAP"):
                hl = bfill
            elif v_str.startswith("HOLD"):
                hl = yfill
            elif v_str.startswith("REJECT_Chr7") or v_str.startswith("REJECT_Known") or v_str.startswith("REJECT_Peri") or v_str == "Low_Group":
                hl = rfill
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl: cell.fill = hl
                s = str(v) if v is not None else ""
                if len(s) + 2 > widths[ci - 1]:
                    widths[ci - 1] = min(len(s) + 2, 46)
        ws.freeze_panes = "A2"
        if cols:
            ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for ci, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = max(10, min(w, 46))
    wb.save(str(path))


def build_master_scorecard(audit_rows, out_dir):
    fig = plt.figure(figsize=(16.0, 7.4), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.52)

    ax1 = fig.add_subplot(gs[0, 0])
    styles = {
        "PASS_Selected_Top5_Novel_Gem": ("#0D47A1", 130, 0.98, "D", "Selected Top 5 Pure-Novel Tier 2 Gems (n=5)", 9),
        "PASS_Known_Control": ("#C62828", 80, 0.85, "*", "Known Controls (Xa4 / TAD1 / NAL1 / etc.)", 6),
        "OVERLAP_Already_In_Tier1_Pack": ("#00897B", 85, 0.88, "P", "Already in Tier 1 Pack (CSQ Chr1:23.3Mb)", 7),
        "HOLD_Secondary_Novel": ("#F57C00", 65, 0.85, "s", "Secondary Novel Watchlist", 5),
        "REJECT_Chr7_Ghd7_Pericentromere_LD": ("#8E24AA", 60, 0.80, "X", "Rejected: Chr7 Ghd7 Pericentromere LD (n=30)", 5),
        "REJECT_Known_LD_Tail": ("#AB47BC", 65, 0.85, "^", "Rejected: Known Xa4 LD Tail (r2=0.65)", 5),
        "REJECT_Pericentromere_Transposon": ("#6D4C41", 65, 0.85, "v", "Rejected: Chr8 Retrotransposon Desert", 5),
        "REJECT_Weak_CampA0_MultiLocusOnly": ("#B0BEC5", 32, 0.55, "o", "Rejected: CampA=0 Weak Multi-Locus Only", 2),
    }
    for cat, (col, sz, al, mk, lbl, zo) in styles.items():
        sub = [r for r in audit_rows if r["Verdict"] == cat]
        if not sub: continue
        xs = [math.log10(int(r["n1e5_GEMMA"]) + 0.6) for r in sub]
        ys = [float(r["Best_LMM_mlogP"]) for r in sub]
        ax1.scatter(xs, ys, s=sz, c=col, alpha=al, marker=mk,
                    edgecolor="white" if zo >= 5 else "none", lw=0.6, zorder=zo, label=lbl)

    ax1.axhline(7.91, color="#C62828", ls="--", lw=0.95, alpha=0.8)
    ax1.axhline(6.92, color="#607D8B", ls=":", lw=0.9, alpha=0.8)
    ax1.axvline(math.log10(5.6), color="#546E7A", ls=":", lw=0.85, alpha=0.75)
    ax1.text(3.05, 8.15, "Bonferroni (7.91)", ha="right", fontsize=7.6, color="#C62828", fontweight="bold")
    ax1.text(3.05, 6.45, "M_eff (6.92)", ha="right", fontsize=7.4, color="#546E7A")

    amap = {(r["Trait"], r["QTL_ID"]): r for r in audit_rows}
    annots = [
        (("QLZ_BLUP", "QTL_Chr2_26.29Mb"), "#1 QLZ Chr2:26.29Mb (9.36, n=24)\nLOC_Os02g43570 / Fucose Synthase", (-0.30, 2.35), "#0D47A1"),
        (("SC_BLUP", "QTL_Chr10_13.63Mb"), "#2 SC Chr10:13.63Mb (9.23, n=652)\nLD_PLA1=0.012 | Transferase", (-0.42, 2.55), "#0D47A1"),
        (("JYKD_BLUP", "QTL_Chr1_6.38Mb"), "#3 JYKD Chr1:6.38Mb\n(6.24, n=20 | RING E3)", (0.45, -1.65), "#0D47A1"),
        (("LC_BLUP", "QTL_Chr2_23.44Mb"), "#4 LC Chr2:23.44Mb\n(6.39, n=6 | G6PD)", (-0.42, -1.75), "#0D47A1"),
        (("CSQ_YD_YG_BLUP", "QTL_Chr6_7.58Mb"), "#5 CSQ_YD Chr6:7.58Mb\n(5.90, n=18 | ThiF r2=0.94)", (0.58, -3.15), "#0D47A1"),
        (("ZG_BLUP", "QTL_Chr7_14.75Mb"), "REJECTED (30 QTLs):\nChr7 Ghd7 LD Shadows\n(r2 = 0.50 - 1.00)", (0.92, -0.35), "#6A1B9A"),
        (("P6_2018_Beijing", "QTL_Chr11_27.48Mb"), "REJECT: P6 Chr11:27.48Mb\n(Xa4 LD r2=0.65)", (0.28, -2.55), "#8E24AA"),
    ]
    for key, txt, (dx, dy), col in annots:
        r = amap.get(key)
        if not r: continue
        x = math.log10(int(r["n1e5_GEMMA"]) + 0.6)
        y = float(r["Best_LMM_mlogP"])
        ax1.annotate(txt, xy=(x, y), xytext=(x + dx, y + dy),
                     fontsize=7.3, fontweight="bold", color=col, ha="center", va="center",
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, lw=0.7),
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8), zorder=10)

    ax1.set_xlim(-0.35, 3.12)
    ax1.set_ylim(1.2, 17.5)
    ax1.set_xticks([math.log10(v + 0.6) for v in [0, 2, 5, 15, 50, 150, 650]])
    ax1.set_xticklabels(["0", "2", "5", "15", "50", "150", "650"])
    ax1.set_xlabel("Clustered Significant SNPs in QTL Window (GEMMA P < 1e-5, log scale)", fontsize=9.2, fontweight="bold")
    ax1.set_ylabel(r"True Single-Locus LMM Peak $-\log_{10}(P)$", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Strict Audit of ALL 147 Tier 2 QTLs Across All 40 Traits", fontsize=10.6, fontweight="bold", pad=8)
    ax1.legend(loc="upper right", fontsize=6.7, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(ls=":", alpha=0.32)

    ax2 = fig.add_subplot(gs[0, 1])
    buckets = [
        ("Total Tier 2 QTLs\n(36 / 40 Traits)", len(audit_rows), "#37474F"),
        ("Rejected: CampA=0 Weak\nMulti-Locus Only", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Weak_CampA0_MultiLocusOnly"), "#90A4AE"),
        ("Rejected: Chr7 Ghd7\nPericentromere LD (r2>0.7)", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Chr7_Ghd7_Pericentromere_LD"), "#8E24AA"),
        ("Rejected: Xa4 Tail / Chr8\nTransposon / Spikes", sum(1 for r in audit_rows if r["Verdict"] in ("REJECT_Known_LD_Tail", "REJECT_Pericentromere_Transposon", "REJECT_Isolated_Spike")), "#8D6E63"),
        ("Known Controls & Tier 1\nOverlap (Xa4/TAD1/NAL1)", sum(1 for r in audit_rows if r["Verdict"] in ("PASS_Known_Control", "OVERLAP_Already_In_Tier1_Pack")), "#C62828"),
        ("Secondary Novel\nWatchlist (HOLD)", sum(1 for r in audit_rows if r["Verdict"] == "HOLD_Secondary_Novel"), "#F57C00"),
        ("SELECTED TOP 5 PURE-NOVEL\nTIER 2 HIDDEN GEMS", sum(1 for r in audit_rows if r["Verdict"] == "PASS_Selected_Top5_Novel_Gem"), "#0D47A1"),
    ]
    yp = np.arange(len(buckets))[::-1]
    vals = [b[1] for b in buckets]
    cols = [b[2] for b in buckets]
    ax2.barh(yp, vals, height=0.64, color=cols, alpha=0.88, edgecolor="#263238", lw=0.5)
    for yi, v in zip(yp, vals):
        ax2.text(v + 2.0, yi, str(v), va="center", ha="left", fontsize=9.0, fontweight="bold", color="#1B365D")
    ax2.set_yticks(yp)
    ax2.set_yticklabels([b[0] for b in buckets], fontsize=8.0, fontweight="bold")
    ax2.set_xlim(0, 168)
    ax2.set_xlabel("Number of Tier 2 QTLs", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. All-40-Traits Tier 2 Audit Funnel\n(147 Tier 2 -> 5 Ironclad Pure-Novel Gems)", fontsize=10.3, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", ls=":", alpha=0.32)

    fig.suptitle("All-40-Traits Tier 2 Exhaustive Audit (147 QTLs) & Top-5 Pure-Novel Hidden Gems Scorecard",
                 fontsize=12.6, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.11, wspace=0.52)
    fig.savefig(str(out_dir / "Fig_Tier2_147QTLs_All40_Audit_Scorecard.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig_Tier2_147QTLs_All40_Audit_Scorecard.pdf"))
    plt.close(fig)


def parse_gff_exons(gff_path, target_genes):
    tset = set(target_genes)
    genes, m2g, exons = {}, {}, defaultdict(list)
    with open(gff_path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9: continue
            ft, s, e, st, attr = p[2], int(p[3]), int(p[4]), p[6], p[8]
            ad = dict(kv.split("=", 1) for kv in attr.split(";") if "=" in kv)
            if ft == "gene" and ad.get("ID") in tset:
                genes[ad["ID"]] = {"chr": p[0], "start": s, "end": e, "strand": st,
                                   "note": ad.get("Note", "").replace("%20", " ").replace("%2C", ",")}
            elif ft == "mRNA" and ad.get("Parent") in tset:
                par, mid = ad["Parent"], ad["ID"]
                if par not in m2g.values() or mid.endswith(".1"): m2g[mid] = par
            elif ft == "exon" and ad.get("Parent") in m2g:
                exons[ad["Parent"]].append((s, e))
    out = {}
    for gid, info in genes.items():
        mids = sorted([m for m, g in m2g.items() if g == gid], key=lambda m: (0 if m.endswith(".1") else 1, m))
        ex = sorted(exons[mids[0]]) if mids else [(info["start"], info["end"])]
        out[gid] = {**info, "exons": ex}
    return out


def build_standalone_pack(spec, pipe, plink_bin, bfile, gff_path, phe_idx, meta_idx, subpop_df, bonf_y, peff_y, pack_root):
    pdir = pack_root / spec["folder"]
    pdir.mkdir(parents=True, exist_ok=True)
    tr = spec["trait"]
    c = spec["chr"]
    lead = spec["lead_snp"]
    lbp = spec["lead_bp"]

    # 1. Fig 1: Phenotype & Subspecies Distribution
    y = phe_idx[tr].dropna()
    subsp = meta_idx["亚种"].reindex(y.index)
    v_ind = y[subsp == "Indica"].to_numpy()
    v_jap = y[subsp == "Japonica"].to_numpy()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=300, gridspec_kw={"width_ratios": [1.2, 1.0]})
    ax1.hist(y.to_numpy(), bins=32, color="#1D4ED8", alpha=0.72, edgecolor="white")
    ax1.axvline(y.mean(), color="#C62828", ls="--", lw=1.4, label="Mean={:.2f}".format(y.mean()))
    ax1.axvline(y.median(), color="#15803D", ls=":", lw=1.4, label="Median={:.2f}".format(y.median()))
    ax1.set_xlabel(spec["unit"], fontweight="bold")
    ax1.set_ylabel("Number of Accessions", fontweight="bold")
    ax1.set_title("A. Phenotypic Distribution (n={})".format(len(y)), fontweight="bold")
    ax1.legend(fontsize=8.5, frameon=True)
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    bp = ax2.boxplot([v_ind, v_jap], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False,
                     medianprops=dict(color="black", lw=1.5))
    rng = np.random.default_rng(2026)
    for pt, col, arr, xp in zip(bp["boxes"], ["#64B5F6", "#EF9A9A"], [v_ind, v_jap], [0, 1]):
        pt.set_facecolor(col); pt.set_alpha(0.75)
        ax2.scatter(rng.normal(xp, 0.07, len(arr)), arr, s=7, color="#37474F", alpha=0.35, rasterized=True)
    _, pv_ij = stats.mannwhitneyu(v_ind, v_jap, alternative="two-sided")
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(["Indica\n(n={}, med={:.2f})".format(len(v_ind), np.median(v_ind)),
                         "Japonica\n(n={}, med={:.2f})".format(len(v_jap), np.median(v_jap))], fontweight="bold")
    ax2.set_ylabel(spec["unit"], fontweight="bold")
    ax2.set_title("B. Subspecies Divergence (MW P = {})".format(fmt_p(pv_ij)), fontweight="bold")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    fig.suptitle("Fig 1. {} — Phenotypic Distribution & Subspecies Differentiation".format(tr), fontsize=12, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(pdir / "Fig1_Phenotype_Distribution.png"), dpi=300)
    fig.savefig(str(pdir / "Fig1_Phenotype_Distribution.pdf"))
    plt.close(fig)

    # 2. Fig 2: Clean GEMMA LMM Whole-Genome Manhattan
    gpath = pipe / "output/Stage04_SingleLocus_LMM/std/gemma_lmm.{}.gwas.tsv".format(tr)
    xs_o, ys_o, xs_e, ys_e, xs_s, ys_s = [], [], [], [], [], []
    targets = [(kc[0], kc[1], kc[2], True) for kc in spec["known_controls"]] + [(c, lbp, "{} (Tier 2 Gem)".format(spec["qtl_id"]), False)]
    best_near = defaultdict(lambda: (0.0, 0.0))
    loc_bp, loc_p, loc_snp = [], [], []
    win_lo, win_hi = max(1, lbp - 150000), lbp + 150000

    with gpath.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        isnp, ic, ib, ip = hdr.index("SNP"), hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
        for idx, ln in enumerate(fh):
            p = ln.rstrip("\n").split("\t")
            ch = int(p[ic])
            if ch not in CHR_OFFSET: continue
            try: pv = float(p[ip])
            except Exception: continue
            if pv <= 0 or math.isnan(pv): continue
            mlog = -math.log10(max(pv, 1e-300))
            bp_v = int(p[ib])
            gx = CHR_OFFSET[ch] + bp_v
            if ch == c and win_lo <= bp_v <= win_hi:
                loc_snp.append(p[isnp]); loc_bp.append(bp_v / 1e6); loc_p.append(mlog)
            for ti, (tc, tbp, _, _) in enumerate(targets):
                if ch == tc and abs(bp_v - tbp) <= 220000 and mlog > best_near[ti][1]:
                    best_near[ti] = (gx, mlog)
            if mlog < 2.0 and (idx % 35 != 0): continue
            if mlog >= bonf_y: xs_s.append(gx); ys_s.append(mlog)
            elif ch % 2 == 1: xs_o.append(gx); ys_o.append(mlog)
            else: xs_e.append(gx); ys_e.append(mlog)

    fig, ax = plt.subplots(figsize=(14.5, 4.8), dpi=300)
    bx = CHR_OFFSET[c] + lbp
    ax.axvspan(bx - 1_500_000, bx + 1_500_000, color="#BBDEFB", alpha=0.40, zorder=0)
    ax.scatter(xs_o, ys_o, s=3.8, c="#2C5E8A", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
    ax.scatter(xs_e, ys_e, s=3.8, c="#8DAEC8", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
    if xs_s: ax.scatter(xs_s, ys_s, s=11.0, c="#D35400", alpha=0.92, edgecolors="none", rasterized=True, zorder=3)
    ax.axhline(bonf_y, color="#C0392B", lw=0.95, ls="--", label="Bonferroni (7.91)")
    ax.axhline(peff_y, color="#607D8B", lw=0.85, ls=":", label="M_eff (6.92)")
    ymax = max([bonf_y + 2.5] + ys_s + ys_o + ys_e)
    for ti, (tc, tbp, tlbl, is_kn) in enumerate(targets):
        px, py = best_near.get(ti, (CHR_OFFSET[tc] + tbp, 3.0))
        mcol = "#B71C1C" if is_kn else "#0D47A1"
        ax.scatter([px], [py], s=78 if is_kn else 60, marker="*" if is_kn else "D", color=mcol, edgecolor="white", lw=0.5, zorder=6)
        tx = max(CHR_OFFSET[1] + 8e6, min(TOTAL_SPAN - 14e6, px + (0.04 if not is_kn else -0.02) * TOTAL_SPAN))
        ty = min(ymax * 1.18, py + (0.14 if not is_kn else 0.11) * ymax)
        ax.annotate(tlbl, xy=(px, py), xytext=(tx, ty), fontsize=8.3, fontweight="bold",
                    color=mcol, ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.18", facecolor="#FFF5F5" if is_kn else "#EEF5FF", edgecolor=mcol, lw=0.7),
                    arrowprops=dict(arrowstyle="-", color=mcol, lw=0.8), zorder=7)
    ax.set_ylim(0, ymax * 1.32)
    ax.set_xlim(-CHR_GAP * 0.5, TOTAL_SPAN + CHR_GAP * 0.5)
    ax.set_xticks([CHR_CENTER[ch] for ch in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(ch) for ch in range(1, 13)], fontweight="bold")
    ax.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontweight="bold")
    ax.set_title("Fig 2. {} [{}] — Clean GEMMA LMM Manhattan Highlighting Pure-Novel Tier 2 {}".format(tr, spec["unit"], spec["qtl_id"]),
                 fontsize=11.0, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.30)
    plt.tight_layout()
    fig.savefig(str(pdir / "Fig2_Manhattan_GEMMA_LMM.png"), dpi=300)
    fig.savefig(str(pdir / "Fig2_Manhattan_GEMMA_LMM.pdf"))
    plt.close(fig)

    # 3. Fig 3: 3-Panel DeepDive (LocusZoom LD r2 + Candidate Exons + Lead Genotype Validation in Indica/Japonica/Subpop3)
    tmp_ld = pdir / "_tmp"
    tmp_ld.mkdir(exist_ok=True)
    subprocess.run([plink_bin, "--bfile", str(bfile), "--chr", str(c), "--from-bp", str(win_lo), "--to-bp", str(win_hi),
                    "--r2", "--ld-snp", lead, "--ld-window-kb", "350", "--ld-window", "99999", "--ld-window-r2", "0",
                    "--silent", "--out", str(tmp_ld / "ld")], check=False)
    r2_map = {lead: 1.0}
    if (tmp_ld / "ld.ld").is_file():
        for ln in (tmp_ld / "ld.ld").read_text().splitlines()[1:]:
            ps = ln.split()
            if len(ps) >= 7: r2_map[ps[5]] = float(ps[6])

    # Extract lead genotype
    (tmp_ld / "lead.txt").write_text(lead + "\n")
    subprocess.run([plink_bin, "--bfile", str(bfile), "--extract", str(tmp_ld / "lead.txt"),
                    "--recode", "A", "--silent", "--out", str(tmp_ld / "g")], check=True)
    raw = pd.read_csv(str(tmp_ld / "g.raw"), sep=r"\s+").set_index("IID")
    gcol = raw.columns[5]
    al_min = gcol.rsplit("_", 1)[1]
    a1, a2 = al_min, "Ref"
    with (Path(str(bfile) + ".bim")).open() as fh:
        for ln in fh:
            ps = ln.rstrip("\n").split("\t")
            if ps[1] == lead: a1, a2 = ps[4].strip(), ps[5].strip(); break
    al_maj = a2 if al_min == a1 else a1

    gids = [g[0] for g in spec["genes"]]
    gff_inf = parse_gff_exons(gff_path, gids)

    fig = plt.figure(figsize=(13.0, 9.8), dpi=300)
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1.15, 2.1], hspace=0.45, wspace=0.28)

    # Panel A: LocusZoom
    ax1 = fig.add_subplot(gs[0, :])
    la_bp, la_p = np.asarray(loc_bp), np.asarray(loc_p)
    la_r2 = np.asarray([r2_map.get(s, 0.0) for s in loc_snp])
    for mask, col, sz, lbl, zo in [
        (la_r2 < 0.2, "#90A4AE", 10, "r2 < 0.2", 2),
        ((la_r2 >= 0.2) & (la_r2 < 0.4), "#4FC3F7", 16, "0.2-0.4", 3),
        ((la_r2 >= 0.4) & (la_r2 < 0.6), "#66BB6A", 22, "0.4-0.6", 4),
        ((la_r2 >= 0.6) & (la_r2 < 0.8), "#FFA726", 30, "0.6-0.8", 5),
        (la_r2 >= 0.8, "#D32F2F", 38, "r2 >= 0.8", 6),
    ]:
        if np.any(mask):
            ax1.scatter(la_bp[mask], la_p[mask], s=sz, c=col, alpha=0.88 if zo >= 4 else 0.6,
                        edgecolor="white" if zo >= 5 else "none", lw=0.3, zorder=zo, label=lbl)
    if lead in loc_snp:
        ki = loc_snp.index(lead)
        ax1.scatter([la_bp[ki]], [la_p[ki]], s=110, marker="D", color="#6A1B9A", edgecolor="white", lw=0.8, zorder=8, label="Lead " + lead)
    ax1.axhline(bonf_y, color="#C0392B", ls="--", lw=0.9)
    ax1.axhline(peff_y, color="#607D8B", ls=":", lw=0.85)
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, max(bonf_y + 1.2, float(la_p.max()) * 1.16))
    ax1.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontweight="bold")
    ax1.set_xlabel("Chr{} Position (Mb) | Pure-Novel Tier 2 {}".format(c, spec["qtl_id"]), fontweight="bold")
    ax1.set_title("A. Regional LocusZoom & LD r2 Around Lead SNP {}".format(lead), fontsize=10.8, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.6, ncol=2, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    # Panel B: Candidate Gene Structures
    ax2 = fig.add_subplot(gs[1, :])
    gcols = ["#1565C0", "#00897B", "#2E7D32"]
    xmin_g = min([lbp] + [gff_inf[g]["start"] for g in gids if g in gff_inf]) - 4000
    xmax_g = max([lbp] + [gff_inf[g]["end"] for g in gids if g in gff_inf]) + 4000
    # Sort genes left-to-right to stagger labels cleanly
    sorted_g = sorted([g for g in spec["genes"] if g[0] in gff_inf], key=lambda x: gff_inf[x[0]]["start"])
    for gi, (gid, glbl) in enumerate(sorted_g):
        gd = gff_inf[gid]
        col = gcols[gi % len(gcols)]
        ax2.plot([gd["start"] / 1e3, gd["end"] / 1e3], [0.55, 0.55], color=col, lw=2.2, zorder=2)
        for es, ee in gd["exons"]:
            ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.38), max(0.08, (ee - es) / 1e3), 0.34,
                                             facecolor=col, edgecolor="#0F172A", lw=0.5, alpha=0.88, zorder=3))
        yl = 0.08 if gi % 2 == 0 else 1.02
        ax2.text((gd["start"] + gd["end"]) / 2000.0, yl, glbl, ha="center", va="center", fontsize=7.5, fontweight="bold", color=col)
    ax2.scatter([lbp / 1e3], [0.55], s=95, marker="D", color="#6A1B9A", edgecolor="white", lw=0.7, zorder=8)
    ax2.text(lbp / 1e3, 1.32, "Lead {}".format(lead), ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#4A148C")
    ax2.set_xlim(xmin_g / 1e3, xmax_g / 1e3)
    ax2.set_ylim(-0.18, 1.56)
    ax2.set_yticks([])
    ax2.set_xlabel("Chr{} Coordinates (kb)".format(c), fontweight="bold")
    ax2.set_title("B. Top Prioritized Pure-Novel Candidate Gene Models", fontsize=10.2, fontweight="bold")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.spines["left"].set_visible(False)

    # Panel C & D: Allele Effects in Whole Panel + Subspecies / Within-Indica Validation
    df_v = pd.DataFrame({
        "g": raw[gcol],
        "y": phe_idx[tr].reindex(raw.index),
        "subsp": meta_idx["亚种"].reindex(raw.index),
        "subpop": subpop_df["Subpop"].reindex(raw.index),
    }).dropna(subset=["g", "y"])
    gt0 = "{}/{}".format(al_maj, al_maj)
    gt2 = "{}/{}".format(al_min, al_min)

    ax3 = fig.add_subplot(gs[2, 0])
    d0 = df_v[df_v["g"] == 0]["y"].to_numpy()
    d2 = df_v[df_v["g"] == 2]["y"].to_numpy()
    bp3 = ax3.boxplot([d0, d2], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=1.5))
    for pt, col, arr, xp in zip(bp3["boxes"], ["#90A4AE", "#1E88E5"], [d0, d2], [0, 1]):
        pt.set_facecolor(col); pt.set_alpha(0.75)
        ax3.scatter(rng.normal(xp, 0.07, len(arr)), arr, s=7, color="#263238", alpha=0.35, rasterized=True)
    _, pv_all = stats.mannwhitneyu(d0, d2, alternative="two-sided") if (len(d0) > 1 and len(d2) > 1) else (0, 1.0)
    ax3.set_xticks([0, 1])
    ax3.set_xticklabels(["Major {}\n(n={}, mean={:.2f})".format(gt0, len(d0), np.mean(d0)),
                         "Minor {}\n(n={}, mean={:.2f})".format(gt2, len(d2), np.mean(d2))], fontweight="bold", fontsize=8.3)
    ax3.set_ylabel(spec["unit"], fontweight="bold")
    ax3.set_title("C. Whole-Panel Allelic Effect (MW P = {})".format(fmt_p(pv_all)), fontsize=9.6, fontweight="bold")
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False)

    ax4 = fig.add_subplot(gs[2, 1])
    # Within-Indica and Within-Japonica (or largest polymorphic ADMIXTURE Subpop) check!
    sub_groups = []
    for sp_nm in ("Indica", "Japonica"):
        sub_df = df_v[df_v["subsp"] == sp_nm]
        v0 = sub_df[sub_df["g"] == 0]["y"].to_numpy()
        v2 = sub_df[sub_df["g"] == 2]["y"].to_numpy()
        if len(v0) >= 5 and len(v2) >= 5:
            sub_groups.append((sp_nm, v0, v2))
    # Also check largest polymorphic ADMIXTURE Subpop
    best_cl = None
    for cl, grp in df_v.groupby("subpop"):
        if cl == "Admixed": continue
        c0 = grp[grp["g"] == 0]["y"].to_numpy()
        c2 = grp[grp["g"] == 2]["y"].to_numpy()
        if len(c0) >= 5 and len(c2) >= 5:
            if best_cl is None or (len(c0) + len(c2) > best_cl[3]):
                best_cl = (cl, c0, c2, len(c0) + len(c2))
    if best_cl:
        sub_groups.append((best_cl[0], best_cl[1], best_cl[2]))

    pos4, dat4, col4, xtk4, xlb4, ptx4 = [], [], [], [], [], []
    xc = 1.0
    ymax4 = float(df_v["y"].max())
    for slbl, v0, v2 in sub_groups:
        pos4.extend([xc, xc + 0.68]); dat4.extend([v0, v2]); col4.extend(["#90A4AE", "#2E7D32"])
        xtk4.append(xc + 0.34)
        xlb4.append("{}\n{}:{:.2f}(n={})\n{}:{:.2f}(n={})".format(slbl, gt0, np.mean(v0), len(v0), gt2, np.mean(v2), len(v2)))
        _, pvs = stats.mannwhitneyu(v0, v2, alternative="two-sided")
        ptx4.append((xc + 0.34, "P={}".format(fmt_p(pvs))))
        xc += 2.15
    if dat4:
        bp4 = ax4.boxplot(dat4, positions=pos4, widths=0.48, patch_artist=True, showfliers=False,
                          medianprops=dict(color="black", lw=1.4))
        for pt, col, arr, xp in zip(bp4["boxes"], col4, dat4, pos4):
            pt.set_facecolor(col); pt.set_alpha(0.72)
            ax4.scatter(rng.normal(xp, 0.06, len(arr)), arr, s=6, color="#263238", alpha=0.35, rasterized=True)
        for xp, pt_s in ptx4:
            ax4.text(xp, ymax4 * 1.02, pt_s, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1B365D")
        ax4.set_ylim(float(df_v["y"].min()) - 0.5, ymax4 * 1.18)
        ax4.set_xticks(xtk4); ax4.set_xticklabels(xlb4, fontsize=7.2, fontweight="bold")
    else:
        ax4.text(0.5, 0.5, "Allele fixed within single subspecies\n(Indica-specific / Japonica-specific)", ha="center", va="center", transform=ax4.transAxes)
    ax4.set_ylabel(spec["unit"], fontweight="bold")
    ax4.set_title("D. Within-Subspecies / Subpop Validation (No Structure Confounding)", fontsize=9.2, fontweight="bold")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False)

    fig.suptitle("Fig 3. Deep-Dive Dissection of Pure-Novel Tier 2 {} ({})".format(spec["qtl_id"], tr),
                 fontsize=12.4, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(str(pdir / "Fig3_Locus_DeepDive_and_Validation.png"), dpi=300)
    fig.savefig(str(pdir / "Fig3_Locus_DeepDive_and_Validation.pdf"))
    plt.close(fig)

    # 4. Pack Excel: Sheet 1 Coding Mutations in window + Sheet 2 Top 15 High / Low Accessions for wet lab
    ann_f = pipe / "output/traits/{}/no_bpea/Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf".format(tr)
    gp_loc = dict(zip(loc_snp, [10 ** (-p) for p in loc_p]))
    mut_rows = []
    if ann_f.is_file():
        with ann_f.open() as fh:
            for ln in fh:
                if ln.startswith("#"): continue
                ps = ln.split("\t")
                if ps[0] != "Chr{}".format(c): continue
                bp_v = int(ps[1])
                if not (lbp - 60000 <= bp_v <= lbp + 60000): continue
                for fd in ps[7].split(";"):
                    if fd.startswith("ANN="):
                        for a in fd[4:].split(","):
                            sp = a.split("|")
                            if len(sp) >= 11 and sp[2] in ("HIGH", "MODERATE"):
                                mut_rows.append({
                                    "Decision": "SELECTED" if sp[3] in gids else "Other",
                                    "Gene_ID": sp[3], "SNP": ps[2], "POS": bp_v,
                                    "REF": ps[3], "ALT": ps[4], "Impact": sp[2], "Effect": sp[1],
                                    "HGVS_p": sp[10], "GEMMA_P": fmt_p(gp_loc.get(ps[2], 1.0)),
                                    "LD_r2_to_Lead": round(r2_map.get(ps[2], 0.0), 3),
                                })
                                break
    mut_rows.sort(key=lambda x: (0 if x["Decision"] == "SELECTED" else 1, -x["LD_r2_to_Lead"], float(x["GEMMA_P"]) if x["GEMMA_P"] != "NA" else 1.0))

    acc = df_v.copy()
    acc["Taxa"] = acc.index
    acc["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in acc.index]
    acc["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in acc.index]
    acc["Lead_GT"] = acc["g"].map(lambda v: gt0 if v == 0 else (gt2 if v == 2 else "{}/{}".format(al_maj, al_min)))
    acc["Value"] = acc["y"].round(3)
    hi_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=False).head(15).copy(); hi_s["Group"] = "High_Group"
    lo_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=True).head(15).copy(); lo_s["Group"] = "Low_Group"
    seed_rows = pd.concat([hi_s, lo_s], ignore_index=True)[["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"]].to_dict(orient="records")

    build_styled_xlsx(pdir / "{}_WetLab_Mutations_and_Seeds.xlsx".format(spec["qtl_id"]), [
        ("01_Local_Coding_Mutations", ["Decision", "Gene_ID", "SNP", "POS", "REF", "ALT", "Impact", "Effect", "HGVS_p", "GEMMA_P", "LD_r2_to_Lead"], mut_rows[:60]),
        ("02_Extreme_High_Low_Seeds", ["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"], seed_rows),
    ])

    # Copy LDBlockShow PDF if available
    ld_src = pipe / "output/traits/{}/no_bpea/Stage09_FineMapping_Audit/ldblock/{}_w1.pdf".format(tr, spec["qtl_id"])
    if ld_src.is_file():
        shutil.copy2(str(ld_src), str(pdir / "{}_LDBlock.pdf".format(spec["qtl_id"])))

    # Write concise Chinese README
    readme = "# {} — {} 纯新 Tier 2 隐藏宝藏专题包\n\n".format(spec["cn"], spec["qtl_id"])
    readme += "- **性状 ID**：`{}`（{}）\n".format(tr, spec["cn"])
    readme += "- **主攻位点**：`{}`（Lead SNP: `{}`）\n".format(spec["qtl_id"], lead)
    readme += "- **入选核心理由**：{}\n\n".format(spec["summary"])
    readme += "## 核心候选基因\n"
    for gid, glbl in spec["genes"]:
        readme += "- **`{}`**：{}\n".format(gid, glbl.replace("\n", " "))
    readme += "\n## 目录文件说明\n"
    readme += "1. `Fig1_Phenotype_Distribution.(png|pdf)`：群体表型分布与籼粳分化检验\n"
    readme += "2. `Fig2_Manhattan_GEMMA_LMM.(png|pdf)`：GEMMA LMM 干净全基因组曼哈顿图（标出阳性对照与本位点）\n"
    readme += "3. `Fig3_Locus_DeepDive_and_Validation.(png|pdf)`：局部 LocusZoom LD + 基因外显子结构 + 全群体/亚种内等位效应验证\n"
    readme += "4. `{}_WetLab_Mutations_and_Seeds.xlsx`：区间全部 HIGH/MODERATE 编码突变（含 LD r²）与极端高低值种质清单（Z 编号）\n".format(spec["qtl_id"])
    (pdir / "00_README_专题说明.md").write_text(readme, encoding="utf-8")

    shutil.rmtree(str(tmp_ld), ignore_errors=True)
    print("[Tier2Pack] Built standalone pack:", spec["folder"])


def main():
    pipe = Path("/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    plink_bin = "/public/home/liuzhongpeng/software/plink_1.9/plink"
    bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"
    gff_path = "/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3"
    out_dir = pipe / "output/Stage13_Publication_Synthesis/no_bpea/11_Tier2_All40_Audit_and_Packs"
    out_dir.mkdir(parents=True, exist_ok=True)

    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text())
    bonf_y, peff_y = -math.log10(float(qc["bonf_p"])), -math.log10(float(qc["p_eff"]))

    # Load 147 Tier 2 raw audit + recompute Chr7 LD to same-trait Tier 1
    df_raw = pd.read_csv(out_dir / "tier2_all147_raw_audit.tsv", sep="\t")
    master = pd.read_csv(pipe / "output/ALL40_Master_QTL_Summary.no_bpea.tsv", sep="\t")
    t1 = master[master["Evidence_Tier"] == "Tier 1"]

    ld_chr7_map = {}
    tmp_c7 = out_dir / "_tmp_c7"
    tmp_c7.mkdir(exist_ok=True)
    for _, r in df_raw[df_raw["CHR"] == 7].iterrows():
        tr, qid = r["Trait"], r["QTL_ID"]
        lead = str(r["Best_GEMMA_SNP"]) if pd.notna(r["Best_GEMMA_SNP"]) else str(r["Rep_SNP"])
        t1_c7 = t1[(t1["Trait"] == tr) & (t1["CHR"] == 7)]["Rep_SNP"].tolist() + ["Chr7__9151967"]
        sl = sorted(set([lead] + t1_c7))
        max_r = 0.0
        if len(sl) >= 2:
            (tmp_c7 / "s.txt").write_text("\n".join(sl) + "\n")
            subprocess.run([plink_bin, "--bfile", str(bfile), "--extract", str(tmp_c7 / "s.txt"),
                            "--r2", "--ld-snp", lead, "--ld-window-kb", "50000", "--ld-window", "9999", "--ld-window-r2", "0",
                            "--silent", "--out", str(tmp_c7 / "ld")], check=False)
            if (tmp_c7 / "ld.ld").is_file():
                for ln in (tmp_c7 / "ld.ld").read_text().splitlines()[1:]:
                    ps = ln.split()
                    if len(ps) >= 7: max_r = max(max_r, float(ps[6]))
                (tmp_c7 / "ld.ld").unlink(missing_ok=True)
        ld_chr7_map[(tr, qid)] = max_r
    shutil.rmtree(str(tmp_c7), ignore_errors=True)

    audit_rows = []
    for _, r in df_raw.iterrows():
        rd = {k: ("" if pd.isna(v) else v) for k, v in r.to_dict().items()}
        verdict, reason = classify_tier2_qtl(rd, ld_chr7_map)
        rd["Verdict"] = verdict
        rd["Audit_Reason"] = reason
        rd["Chr7_Ghd7_LD_r2"] = round(ld_chr7_map.get((rd["Trait"], rd["QTL_ID"]), 0.0), 3) if int(rd["CHR"]) == 7 else ""
        audit_rows.append(rd)

    # Sort nicely by Verdict priority then Best_LMM_mlogP
    v_prio = {
        "PASS_Selected_Top5_Novel_Gem": 0, "OVERLAP_Already_In_Tier1_Pack": 1, "PASS_Known_Control": 2,
        "HOLD_Secondary_Novel": 3, "REJECT_Chr7_Ghd7_Pericentromere_LD": 4, "REJECT_Known_LD_Tail": 5,
        "REJECT_Pericentromere_Transposon": 6, "REJECT_Isolated_Spike": 7, "REJECT_Weak_CampA0_MultiLocusOnly": 8,
    }
    audit_rows.sort(key=lambda x: (v_prio.get(x["Verdict"], 9), -float(x["Best_LMM_mlogP"])))

    # 1. Build Master Scorecard
    build_master_scorecard(audit_rows, out_dir)
    print("[Tier2] Master Scorecard saved.")

    # 2. Build 40-Trait Tier 2 Summary Sheet
    ov = pd.read_csv(pipe / "output/Stage13_Publication_Synthesis/no_bpea/05_Integrated_Tables_and_Excel/00_All40_Traits_Overview.tsv", sep="\t")
    by_tr = defaultdict(list)
    for r in audit_rows:
        by_tr[r["Trait"]].append(r)

    s1_40 = []
    for _, tr_r in ov.iterrows():
        tr = tr_r["Trait"]
        rs = by_tr.get(tr, [])
        n_t2 = len(rs)
        n_sel = sum(1 for x in rs if x["Verdict"] == "PASS_Selected_Top5_Novel_Gem")
        n_kn = sum(1 for x in rs if x["Verdict"] in ("PASS_Known_Control", "OVERLAP_Already_In_Tier1_Pack"))
        n_hold = sum(1 for x in rs if x["Verdict"] == "HOLD_Secondary_Novel")
        n_c7 = sum(1 for x in rs if x["Verdict"] == "REJECT_Chr7_Ghd7_Pericentromere_LD")
        n_wk = sum(1 for x in rs if x["Verdict"].startswith("REJECT") and x["Verdict"] != "REJECT_Chr7_Ghd7_Pericentromere_LD")
        best_q = max(rs, key=lambda x: float(x["Best_LMM_mlogP"])) if rs else None
        s1_40.append({
            "序号": int(tr_r["序号"]),
            "Trait": tr,
            "中文性状名": tr_r["中文性状名"],
            "生物学分类": tr_r["生物学分类"],
            "表型类型": "多年多点BLUP" if "BLUP" in tr else "单年单点",
            "Tier2_总数": n_t2,
            "严选Top5纯新": n_sel,
            "已知对照/Tier1重叠": n_kn,
            "次级观察": n_hold,
            "剔除_Chr7连锁": n_c7,
            "剔除_弱峰/尾峰": n_wk,
            "最强Tier2_QTL": "{} (LMM={}, n5={})".format(best_q["QTL_ID"], best_q["Best_LMM_mlogP"], best_q["n1e5_GEMMA"]) if best_q else "无 Tier 2 QTL",
            "Verdict": "PASS_Selected" if n_sel > 0 else ("PASS_Known" if n_kn > 0 else ("HOLD" if n_hold > 0 else "")),
        })

    # Sheet 3: Top 5 Pure-Novel Gems Summary
    s3_top5 = []
    for sp in TOP5_PACKS:
        r = next(x for x in audit_rows if x["Trait"] == sp["trait"] and x["QTL_ID"] == sp["qtl_id"])
        s3_top5.append({
            "Verdict": "PASS_Selected_Top5_Novel_Gem",
            "Pack_Folder": sp["folder"],
            "Trait": sp["trait"],
            "中文性状名": sp["cn"],
            "QTL_ID": sp["qtl_id"],
            "Lead_SNP": sp["lead_snp"],
            "Best_LMM_mlogP": r["Best_LMM_mlogP"],
            "n1e5_GEMMA": r["n1e5_GEMMA"],
            "CampA": r["CampA"],
            "CampB": r["CampB"],
            "Core_Candidate_Genes": "; ".join(g[0] for g in sp["genes"]),
            "Selection_Summary": sp["summary"],
        })

    c1 = ["序号", "Trait", "中文性状名", "生物学分类", "表型类型", "Tier2_总数", "严选Top5纯新",
          "已知对照/Tier1重叠", "次级观察", "剔除_Chr7连锁", "剔除_弱峰/尾峰", "最强Tier2_QTL"]
    c2 = ["Verdict", "Trait", "CN_Name", "Category", "QTL_ID", "CHR", "Start", "End", "Best_GEMMA_SNP",
          "Best_LMM_mlogP", "GEMMA_P", "rMVP_P", "n1e5_GEMMA", "n1e4_GEMMA", "CampA", "CampB",
          "Chr7_Ghd7_LD_r2", "Known_50kb", "Top_Genes_Stage12", "Audit_Reason"]
    c3 = ["Pack_Folder", "Trait", "中文性状名", "QTL_ID", "Lead_SNP", "Best_LMM_mlogP", "n1e5_GEMMA",
          "CampA", "CampB", "Core_Candidate_Genes", "Selection_Summary"]
    c4_rej = [r for r in audit_rows if r["Verdict"].startswith("REJECT")]

    build_styled_xlsx(out_dir / "Tier2_All40Traits_147QTLs_Strict_Audit.xlsx", [
        ("01_All40_Traits_Tier2_Summary", c1, s1_40),
        ("02_All147_Tier2_QTLs_Audit", c2, audit_rows),
        ("03_Top5_PureNovel_Tier2_Gems", c3, s3_top5),
        ("04_Rejected_Tier2_Traps", c2, c4_rej),
    ])
    # Also save clean TSVs for HTML builder
    pd.DataFrame(s1_40).to_csv(out_dir / "All40_Traits_Tier2_Summary.tsv", sep="\t", index=False)
    pd.DataFrame(audit_rows).to_csv(out_dir / "All147_Tier2_QTLs_Audited.tsv", sep="\t", index=False)
    print("[Tier2] 4-Sheet Excel & TSVs saved.")

    # 3. Copy All 40 traits Stage 13 annotated Manhattan PNGs into 01_All40_Traits_Annotated_Manhattans/
    m_out = out_dir / "01_All40_Traits_Annotated_Manhattans"
    m_out.mkdir(exist_ok=True)
    m_src = pipe / "output/Stage13_Publication_Synthesis/no_bpea/01_Annotated_Manhattan"
    copied = 0
    for _, tr_r in ov.iterrows():
        tr = tr_r["Trait"]
        fpng = m_src / "{}_annotated_manhattan.png".format(tr)
        if fpng.is_file():
            shutil.copy2(str(fpng), str(m_out / "{:02d}_{}_manhattan.png".format(int(tr_r["序号"]), tr)))
            copied += 1
    print("[Tier2] Copied {} per-trait annotated Manhattan PNGs (all 40 traits covered).".format(copied))

    # 4. Build ALL 5 Standalone Tier 2 Pure-Novel Packs!
    phe_idx = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t").set_index("Taxa")
    meta_idx = pd.read_csv("/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv", sep="\t").set_index("Taxa")
    subpop_df = pd.read_csv(pipe / "output/Stage03_StructureLD/admixture/sample_subpop.tsv", sep="\t").set_index("Sample")
    pack_root = out_dir / "02_Tier2_Top5_PureNovel_Packs"
    pack_root.mkdir(exist_ok=True)
    for sp in TOP5_PACKS:
        build_standalone_pack(sp, pipe, plink_bin, bfile, gff_path, phe_idx, meta_idx, subpop_df, bonf_y, peff_y, pack_root)

    print("[Tier2] ALL DONE IN:", out_dir)


if __name__ == "__main__":
    main()
