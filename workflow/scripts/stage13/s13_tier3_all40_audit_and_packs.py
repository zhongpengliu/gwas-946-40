#!/usr/bin/env python3
"""
All-40-Traits Tier 3 Exhaustive Audit (2,257 QTLs) & Top-6 Pure-Novel Hidden Gems Standalone Packs.
Writes into:
  <pipeline>/output/Stage13_Publication_Synthesis/no_bpea/12_Tier3_All40_Audit_and_Packs/
"""

import json
import math
import shutil
import subprocess
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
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

TOP6_PACKS = [
    {
        "folder": "01_ZFNS_TotalTillers_Chr9_21.34Mb",
        "trait": "ZFNS_2018_Nanning",
        "cn": "总分蘖数（2018南宁）",
        "unit": "Total Tillers (2018 Nanning)",
        "qtl_id": "QTL_Chr9_21.34Mb",
        "chr": 9,
        "lead_snp": "Chr9__21342815",
        "lead_bp": 21342815,
        "genes": [
            ("LOC_Os09g37000", "#1 26S Proteasome Subunit\n(LOC_Os09g37000, 0.6kb)"),
            ("LOC_Os09g37006", "#2 LOC_Os09g37006\n(DUF protein, 0.7kb)"),
        ],
        "known_controls": [(3, 16733441, "GS3 region"), (1, 38382000, "sd1")],
        "summary": "4/4单基因座LMM全过线(7.81, 逼近Bonferroni 7.91, n5=10, 0已知基因)；在粳稻Subpop4内部极显著(5.34 vs 5.87, MW P=2.40e-12)，主峰距26S蛋白酶体非ATP酶调节亚基LOC_Os09g37000仅0.6 kb！",
    },
    {
        "folder": "02_YCZG_PrimaryBranches_Chr7_19.61Mb",
        "trait": "YCZG_BLUP",
        "cn": "一次枝梗（8环境BLUP）",
        "unit": "Primary Panicle Branches BLUP",
        "qtl_id": "QTL_Chr7_19.61Mb",
        "chr": 7,
        "lead_snp": "Chr7__19585610",
        "lead_bp": 19585610,
        "genes": [
            ("LOC_Os07g32761", "#1 LOC_Os07g32761\n(7.7kb from Lead)"),
            ("LOC_Os07g32774", "#2 Chorismate Mutase\n(LOC_Os07g32774, 12.9kb)"),
            ("LOC_Os07g32790", "#3 Ankyrin Repeat\n(LOC_Os07g32790, 28.6kb)"),
        ],
        "known_controls": [(7, 9152000, "Ghd7 (Tier 1)"), (4, 31210000, "NAL1")],
        "summary": "8环境BLUP实峰(LMM=6.07, n5=16, 0已知基因, 独立于Ghd7)；在粳稻Subpop4内部一次枝梗直增+2.45个(10.66 -> 13.11, MW P=1.08e-14)！",
    },
    {
        "folder": "03_JYJD_FlagLeafAngle_Chr10_8.19Mb",
        "trait": "JYJD_BLUP",
        "cn": "剑叶角度（4环境BLUP）",
        "unit": "Flag Leaf Angle BLUP (deg)",
        "qtl_id": "QTL_Chr10_8.19Mb",
        "chr": 10,
        "lead_snp": "Chr10__8191746",
        "lead_bp": 8191746,
        "genes": [
            ("LOC_Os10g16430", "#1 LOC_Os10g16430\n(0.5kb from Lead)"),
            ("LOC_Os10g16440", "#2 CUE Ubiquitin-Binding\n(LOC_Os10g16440, 2.0kb)"),
        ],
        "known_controls": [(1, 38382000, "sd1"), (8, 8670000, "Tier1 Chr8:8.67Mb")],
        "summary": "4/4单基因座LMM全过线(7.30, n5=54连片大峰, 0已知基因)；在粳稻Subpop4内部剑叶角度直差+11.7度(40.3 vs 52.0 deg, MW P=1.41e-05)，主峰紧贴泛素结合蛋白CUE结构域基因LOC_Os10g16440(2.0 kb)！",
    },
    {
        "folder": "04_P6_Xoo_Resistance_Chr6_17.63Mb",
        "trait": "P6_2018_Beijing",
        "cn": "抗白叶枯病P6小种（2018北京）",
        "unit": "Xoo Race P6 Lesion Length (cm)",
        "qtl_id": "QTL_Chr6_17.63Mb",
        "chr": 6,
        "lead_snp": "Chr6__17615743",
        "lead_bp": 17615743,
        "genes": [
            ("LOC_Os06g30480", "#1 LOC_Os06g30480\n(1.6kb from Lead)"),
            ("LOC_Os06g30470", "#2 LOC_Os06g30470\n(2.9kb from Lead)"),
            ("LOC_Os06g30460", "#3 Acyltransferase\n(LOC_Os06g30460, 6.1kb)"),
        ],
        "known_controls": [(5, 420429, "xa5 (Tier 1)"), (11, 28093557, "Xa4 / Xa47")],
        "summary": "意外挖出的抗白叶枯病P6小种(PXO99A)双亚种同向独立新位点(LMM=6.21, n5=13, LD_xa5=0.103, 0已知基因)！在籼稻(25.4 vs 31.6cm, P=5.27e-10)与粳稻Subpop4(21.5 vs 26.6cm, P=0.0044)同步验证！",
    },
    {
        "folder": "05_QLZ_GrainWeight_Chr4_5.10Mb",
        "trait": "QLZ_BLUP",
        "cn": "千粒重（12环境BLUP）",
        "unit": "1000-Grain Weight BLUP (g)",
        "qtl_id": "QTL_Chr4_5.10Mb",
        "chr": 4,
        "lead_snp": "Chr4__5100288",
        "lead_bp": 5100288,
        "genes": [
            ("LOC_Os04g09520", "#1 LTPL59\n(LOC_Os04g09520, 1.6kb)"),
            ("LOC_Os04g09530", "#2 PPR Protein\n(LOC_Os04g09530, 11.4kb)"),
        ],
        "known_controls": [(3, 16733441, "GS3 (Tier 1)"), (5, 5361000, "GW5 (Tier 1)")],
        "summary": "12环境高遗传力(H2=0.917)纯新千粒重位点(LMM=6.51, n5=7, 0已知基因)；在粳稻Subpop4内部千粒重直增+2.79g(23.17 -> 25.96g, MW P=1.31e-05)，主峰距脂转移蛋白LTPL59仅1.6 kb！",
    },
    {
        "folder": "06_NLhlard_ColdRoot_Chr6_10.89Mb",
        "trait": "NLhlard_24HaiNroom",
        "cn": "耐冷-平均根径ard（2024海南室内）",
        "unit": "Cold Root Avg Diameter (mm)",
        "qtl_id": "QTL_Chr6_10.89Mb",
        "chr": 6,
        "lead_snp": "Chr6__10886119",
        "lead_bp": 10886119,
        "genes": [
            ("LOC_Os06g19130", "#1 LOC_Os06g19130\n(Lead INSIDE gene, 0.0kb)"),
            ("LOC_Os06g19120", "#2 LOC_Os06g19120\n(8.8kb from Lead)"),
        ],
        "known_controls": [],
        "summary": "全部耐冷根系性状中最扎实的纯新实峰(LMM=6.28, n5=6, 0已知基因)；籼稻(P=0.023)与粳稻Subpop4(P=0.0094)双亚种同向验证，主峰直接砸在LOC_Os06g19130基因内部(0.0 kb)！",
    },
]
TOP6_KEYS = {(p["trait"], p["qtl_id"]) for p in TOP6_PACKS}


def fmt_p(p):
    try:
        v = float(p)
        if math.isnan(v): return "NA"
        return "{:.2e}".format(v) if v < 1e-3 else "{:.4f}".format(v)
    except Exception:
        return "NA"


def classify_tier3_qtl(r):
    tr, qid = r["Trait"], r["QTL_ID"]
    mlog = float(r["Best_LMM_mlogP"])
    n5 = int(r["n1e5_GEMMA"])
    ca = int(r["CampA"])
    qc = str(r.get("QC_Flag", ""))
    kg = str(r.get("Known_50kb", "") or "")
    if kg == "nan": kg = ""

    if (tr, qid) in TOP6_KEYS:
        return ("PASS_Selected_Top6_Tier3_Gem",
                "★ Top6 严选纯新Tier3隐藏宝藏: 实峰(LMM={:.2f}, n5={}) + 0已知基因 + 独立LD + 同亚群内部显著验证".format(mlog, n5))
    if (tr, qid) == ("LK_BLUP", "QTL_Chr2_26.29Mb"):
        return ("PLEIOTROPIC_Matches_Tier2_Gem1",
                "与Tier2头号宝藏(QLZ_BLUP Chr2:26.29Mb)为同一位点(LMM=7.29, n5=18, Subpop4 P=1.9e-7)，证实一因多效(粒宽+千粒重)！")
    if qc != "PASS":
        return ("REJECT_Demoted_WARN_InterChrLD",
                "触发Stage08跨染色体LD降级警示(QC={}, InterChr r2={})，属已知大效基因跨染色体连锁影".format(qc, r.get("Max_InterChr_r2", "")))
    if (tr, qid) in {("CSQ_field_lowmidlat_BLUP", "QTL_Chr1_36.34Mb"), ("ECZG_BLUP", "QTL_Chr1_7.08Mb"), ("LH_BLUP", "QTL_Chr8_6.82Mb")}:
        return ("HOLD_Subpop_or_TE_Caution",
                "虽有LMM实峰({:.2f}, n5={})，但同亚群内验证不显著或处于着丝粒转座子富集区，列为次级观察".format(mlog, n5))
    if kg and mlog >= 6.0 and n5 >= 5:
        return ("PASS_Known_Control_Tier3",
                "50kb内命中已知克隆基因({})且具LMM实峰(LMM={:.2f}, n5={})".format(kg.split(";")[0], mlog, n5))
    if ca >= 1 and n5 <= 2:
        return ("REJECT_Isolated_SingleSNP_Spike",
                "孤立1-2点单点毛刺(n5={})，缺乏连续LD峰支撑(LMM={:.2f})".format(n5, mlog))
    if ca >= 1:
        return ("HOLD_Moderate_SingleCampA",
                "仅单阵营CampA过线(LMM={:.2f}, n5={})，未达多模型共识或已有附近大峰，列为探索备用".format(mlog, n5))
    return ("REJECT_Single_MultiLocus_Exploratory",
            "仅1款多基因座软件检出(CampA=0, 最高LMM={:.2f}, n5={})，属全基因组探索性背景信号".format(mlog, n5))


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
            v_str = str(row.get("Verdict", row.get("Group", "")))
            hl = None
            if v_str.startswith("PASS_Selected") or v_str == "High_Group": hl = gfill
            elif v_str.startswith("PLEIOTROPIC") or v_str.startswith("PASS_Known"): hl = bfill
            elif v_str.startswith("HOLD"): hl = yfill
            elif v_str.startswith("REJECT_Demoted") or v_str == "Low_Group": hl = rfill
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl and ri <= 400: cell.fill = hl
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
    fig = plt.figure(figsize=(16.5, 7.6), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.52)

    ax1 = fig.add_subplot(gs[0, 0])
    styles = [
        ("PASS_Selected_Top6_Tier3_Gem", "#0D47A1", 125, 0.98, "D", "Selected Top 6 Pure-Novel Tier 3 Gems", 9),
        ("PLEIOTROPIC_Matches_Tier2_Gem1", "#00897B", 105, 0.96, "P", "Pleiotropic Confirm of Tier 2 #1 (LK)", 8),
        ("PASS_Known_Control_Tier3", "#C62828", 76, 0.88, "*", "Known Controls with Solid LMM Peak", 6),
        ("HOLD_Subpop_or_TE_Caution", "#F57C00", 65, 0.88, "s", "Caution: Subpop/TE Check", 6),
        ("HOLD_Moderate_SingleCampA", "#FFB74D", 40, 0.74, "s", "Moderate Single CampA Watchlist", 4),
        ("REJECT_Demoted_WARN_InterChrLD", "#8E24AA", 38, 0.75, "X", "Rejected: Demoted WARN_InterChrLD", 5),
        ("REJECT_Isolated_SingleSNP_Spike", "#6D4C41", 34, 0.70, "v", "Rejected: Isolated 1-2 SNP Spikes", 4),
        ("REJECT_Single_MultiLocus_Exploratory", "#CFD8DC", 14, 0.40, "o", "Rejected: CampA=0 Single Multi-Locus Only", 2),
    ]
    for cat, col, sz, al, mk, base_lbl, zo in styles:
        sub = [r for r in audit_rows if r["Verdict"] == cat]
        if not sub:
            continue
        xs = [math.log10(int(r["n1e5_GEMMA"]) + 0.6) for r in sub]
        ys = [float(r["Best_LMM_mlogP"]) for r in sub]
        lbl = "{} (n={:,})".format(base_lbl, len(sub))
        ax1.scatter(xs, ys, s=sz, c=col, alpha=al, marker=mk,
                    edgecolor="white" if zo >= 6 else "none", lw=0.5, zorder=zo, label=lbl, rasterized=(zo <= 3))

    ax1.axhline(7.91, color="#C62828", ls="--", lw=0.95, alpha=0.8)
    ax1.axhline(6.92, color="#607D8B", ls=":", lw=0.9, alpha=0.8)
    ax1.axvline(math.log10(5.6), color="#546E7A", ls=":", lw=0.85, alpha=0.75)
    ax1.text(2.88, 8.12, "Bonferroni (7.91)", ha="right", fontsize=7.6, color="#C62828", fontweight="bold")
    ax1.text(2.88, 6.55, "M_eff (6.92)", ha="right", fontsize=7.4, color="#546E7A")

    amap = {(r["Trait"], r["QTL_ID"]): r for r in audit_rows}
    annots = [
        (("ZFNS_2018_Nanning", "QTL_Chr9_21.34Mb"), "#1 ZFNS Chr9:21.34Mb\n(7.81, Sp4 P=2.4e-12)", (0.36, 10.65), "#0D47A1"),
        (("JYJD_BLUP", "QTL_Chr10_8.19Mb"), "#3 JYJD Chr10:8.19Mb\n(7.30, n=54, CUE)", (1.88, 9.65), "#0D47A1"),
        (("LK_BLUP", "QTL_Chr2_26.29Mb"), "Pleiotropic LK Chr2:26.29Mb\n(=Tier2 QLZ #1, P=1.9e-7)", (1.16, 11.45), "#00695C"),
        (("QLZ_BLUP", "QTL_Chr4_5.10Mb"), "#5 QLZ Chr4:5.10Mb\n(6.51, LTPL59)", (0.28, 9.05), "#0D47A1"),
        (("NLhlard_24HaiNroom", "QTL_Chr6_10.89Mb"), "#6 NLhlard Chr6:10.89Mb\n(6.28, Ind+Jap Valid)", (0.24, 5.10), "#0D47A1"),
        (("P6_2018_Beijing", "QTL_Chr6_17.63Mb"), "#4 P6 Xoo Chr6:17.63Mb\n(6.21, Ind+Jap Valid!)", (2.15, 5.15), "#0D47A1"),
        (("YCZG_BLUP", "QTL_Chr7_19.61Mb"), "#2 YCZG Chr7:19.61Mb\n(6.07, Sp4 P=1.1e-14)", (2.15, 3.25), "#0D47A1"),
    ]
    for key, txt, (tx, ty), col in annots:
        r = amap.get(key)
        if not r:
            continue
        x = math.log10(int(r["n1e5_GEMMA"]) + 0.6)
        y = float(r["Best_LMM_mlogP"])
        ax1.annotate(txt, xy=(x, y), xytext=(tx, ty),
                     fontsize=7.0, fontweight="bold", color=col, ha="center", va="center",
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, lw=0.7),
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8), zorder=10)

    ax1.set_xlim(-0.35, 2.95)
    ax1.set_ylim(0.5, 12.6)
    ax1.set_xticks([math.log10(v + 0.6) for v in [0, 2, 5, 15, 50, 150, 400]])
    ax1.set_xticklabels(["0", "2", "5", "15", "50", "150", "400"])
    ax1.set_xlabel("Clustered Significant SNPs in QTL Window (GEMMA P < 1e-5, log scale)", fontsize=9.2, fontweight="bold")
    ax1.set_ylabel(r"True Single-Locus LMM Peak $-\log_{10}(P)$", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Strict Audit of ALL 2,257 Tier 3 QTLs Across All 40 Traits", fontsize=10.6, fontweight="bold", pad=8)
    ax1.legend(loc="upper right", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.92)
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
    ax1.grid(ls=":", alpha=0.32)

    ax2 = fig.add_subplot(gs[0, 1])
    buckets = [
        ("Total Tier 3 QTLs\n(All 40 Traits)", len(audit_rows), "#37474F"),
        ("Rejected: Single Multi-Locus\nExploratory (CampA=0)", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Single_MultiLocus_Exploratory"), "#90A4AE"),
        ("Rejected: Demoted\nWARN_InterChrLD", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Demoted_WARN_InterChrLD"), "#8E24AA"),
        ("Rejected: Isolated 1-2 SNP\nSpikes (CampA>=1)", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Isolated_SingleSNP_Spike"), "#8D6E63"),
        ("Moderate Watchlist / Known\nControls / Caution", sum(1 for r in audit_rows if r["Verdict"] in ("HOLD_Moderate_SingleCampA", "HOLD_Subpop_or_TE_Caution", "PASS_Known_Control_Tier3")), "#F57C00"),
        ("Pleiotropic Confirmation of\nTier 2 #1 (LK Chr2:26.29Mb)", sum(1 for r in audit_rows if r["Verdict"] == "PLEIOTROPIC_Matches_Tier2_Gem1"), "#00897B"),
        ("SELECTED TOP 6 PURE-NOVEL\nTIER 3 HIDDEN GEMS", sum(1 for r in audit_rows if r["Verdict"] == "PASS_Selected_Top6_Tier3_Gem"), "#0D47A1"),
    ]
    yp = np.arange(len(buckets))[::-1]
    vals = [b[1] for b in buckets]
    cols = [b[2] for b in buckets]
    ax2.barh(yp, vals, height=0.64, color=cols, alpha=0.88, edgecolor="#263238", lw=0.5)
    for yi, v in zip(yp, vals):
        ax2.text(v + 30, yi, "{:,}".format(v), va="center", ha="left", fontsize=9.0, fontweight="bold", color="#1B365D")
    ax2.set_yticks(yp)
    ax2.set_yticklabels([b[0] for b in buckets], fontsize=8.0, fontweight="bold")
    ax2.set_xlim(0, 2650)
    ax2.set_xlabel("Number of Tier 3 QTLs", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. All-40-Traits Tier 3 Audit Funnel\n(2,257 Exploratory -> 6 Verified Pure-Novel Gems)", fontsize=10.2, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", ls=":", alpha=0.32)

    fig.suptitle("All-40-Traits Tier 3 Exhaustive Audit (2,257 QTLs) & Top-6 Hidden Gems Scorecard",
                 fontsize=12.6, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.11, wspace=0.52)
    fig.savefig(str(out_dir / "Fig_Tier3_2257QTLs_All40_Audit_Scorecard.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig_Tier3_2257QTLs_All40_Audit_Scorecard.pdf"))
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
    tr, c, lead, lbp = spec["trait"], spec["chr"], spec["lead_snp"], spec["lead_bp"]

    # 1. Fig 1: Phenotype & Subspecies
    y = phe_idx[tr].dropna()
    subsp = meta_idx["亚种"].reindex(y.index)
    v_ind, v_jap = y[subsp == "Indica"].to_numpy(), y[subsp == "Japonica"].to_numpy()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=300, gridspec_kw={"width_ratios": [1.2, 1.0]})
    ax1.hist(y.to_numpy(), bins=30, color="#1D4ED8", alpha=0.72, edgecolor="white")
    ax1.axvline(y.mean(), color="#C62828", ls="--", lw=1.4, label="Mean={:.2f}".format(y.mean()))
    ax1.axvline(y.median(), color="#15803D", ls=":", lw=1.4, label="Median={:.2f}".format(y.median()))
    ax1.set_xlabel(spec["unit"], fontweight="bold"); ax1.set_ylabel("Accessions", fontweight="bold")
    ax1.set_title("A. Phenotypic Distribution (n={})".format(len(y)), fontweight="bold")
    ax1.legend(fontsize=8.5, frameon=True); ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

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
    fig.suptitle("Fig 1. {} [{}] — Phenotype & Subspecies".format(tr, spec["unit"]), fontsize=11.8, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(pdir / "Fig1_Phenotype_Distribution.png"), dpi=300)
    fig.savefig(str(pdir / "Fig1_Phenotype_Distribution.pdf"))
    plt.close(fig)

    # 2. Fig 2: Clean GEMMA LMM Whole-Genome Manhattan
    gpath = pipe / "output/Stage04_SingleLocus_LMM/std/gemma_lmm.{}.gwas.tsv".format(tr)
    xs_o, ys_o, xs_e, ys_e, xs_s, ys_s = [], [], [], [], [], []
    targets = [(kc[0], kc[1], kc[2], True) for kc in spec["known_controls"]] + [(c, lbp, "{} (Tier 3 Gem)".format(spec["qtl_id"]), False)]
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
    ax.set_ylim(0, ymax * 1.32); ax.set_xlim(-CHR_GAP * 0.5, TOTAL_SPAN + CHR_GAP * 0.5)
    ax.set_xticks([CHR_CENTER[ch] for ch in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(ch) for ch in range(1, 13)], fontweight="bold")
    ax.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontweight="bold")
    ax.set_title("Fig 2. {} [{}] — Clean GEMMA LMM Manhattan Highlighting Tier 3 Gem {}".format(tr, spec["unit"], spec["qtl_id"]),
                 fontsize=11.0, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="y", ls=":", alpha=0.30)
    plt.tight_layout()
    fig.savefig(str(pdir / "Fig2_Manhattan_GEMMA_LMM.png"), dpi=300)
    fig.savefig(str(pdir / "Fig2_Manhattan_GEMMA_LMM.pdf"))
    plt.close(fig)

    # 3. Fig 3: LocusZoom + Gene Models + Subpop Validation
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
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1.25, 2.1], hspace=0.45, wspace=0.28)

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
    ax1.axhline(bonf_y, color="#C0392B", ls="--", lw=0.9); ax1.axhline(peff_y, color="#607D8B", ls=":", lw=0.85)
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, max(bonf_y + 1.0, float(la_p.max()) * 1.18))
    ax1.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontweight="bold")
    ax1.set_xlabel("Chr{} Position (Mb) | Pure-Novel Tier 3 {}".format(c, spec["qtl_id"]), fontweight="bold")
    ax1.set_title("A. Regional LocusZoom & LD r2 Around Lead SNP {}".format(lead), fontsize=10.8, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.6, ncol=2, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    ax2 = fig.add_subplot(gs[1, :])
    gcols = ["#1565C0", "#00897B", "#2E7D32"]
    sorted_g = sorted([g for g in spec["genes"] if g[0] in gff_inf], key=lambda x: gff_inf[x[0]]["start"])
    raw_lo = min([lbp] + [gff_inf[g[0]]["start"] for g in sorted_g])
    raw_hi = max([lbp] + [gff_inf[g[0]]["end"] for g in sorted_g])
    gpad = max(3500, int(0.22 * max(8000, raw_hi - raw_lo)))
    xmin_g, xmax_g = raw_lo - gpad, raw_hi + gpad
    n_sg = len(sorted_g)
    for gi, (gid, glbl) in enumerate(sorted_g):
        gd = gff_inf[gid]
        col = gcols[gi % len(gcols)]
        ax2.plot([gd["start"] / 1e3, gd["end"] / 1e3], [0.55, 0.55], color=col, lw=2.2, zorder=2)
        for es, ee in gd["exons"]:
            ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.38), max(0.08, (ee - es) / 1e3), 0.34,
                                             facecolor=col, edgecolor="#0F172A", lw=0.5, alpha=0.88, zorder=3))
        mid_kb = (gd["start"] + gd["end"]) / 2000.0
        if n_sg == 3:
            # Spread 3 close genes across left-bottom, center-top, right-bottom cleanly
            if gi == 0:
                ax2.annotate(glbl, xy=(mid_kb, 0.36), xytext=(mid_kb - gpad * 0.25 / 1e3, 0.04),
                             ha="right", va="center", fontsize=7.4, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
            elif gi == 1:
                ax2.annotate(glbl, xy=(mid_kb, 0.74), xytext=(mid_kb, 1.05),
                             ha="center", va="center", fontsize=7.4, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
            else:
                ax2.annotate(glbl, xy=(mid_kb, 0.36), xytext=(mid_kb + gpad * 0.25 / 1e3, 0.04),
                             ha="left", va="center", fontsize=7.4, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6))
        else:
            yl = 0.06 if gi % 2 == 0 else 1.04
            ax2.text(mid_kb, yl, glbl, ha="center", va="center", fontsize=7.5, fontweight="bold", color=col)
    ax2.scatter([lbp / 1e3], [0.55], s=95, marker="D", color="#6A1B9A", edgecolor="white", lw=0.7, zorder=8)
    ax2.text(lbp / 1e3, 1.34, "Lead {}".format(lead), ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#4A148C")
    ax2.set_xlim(xmin_g / 1e3, xmax_g / 1e3); ax2.set_ylim(-0.20, 1.62); ax2.set_yticks([])
    ax2.set_xlabel("Chr{} Coordinates (kb)".format(c), fontweight="bold")
    ax2.set_title("B. Nearest Non-Transposon Candidate Gene Models", fontsize=10.2, fontweight="bold")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.spines["left"].set_visible(False)

    df_v = pd.DataFrame({
        "g": raw[gcol], "y": phe_idx[tr].reindex(raw.index),
        "subsp": meta_idx["亚种"].reindex(raw.index), "subpop": subpop_df["Subpop"].reindex(raw.index),
    }).dropna(subset=["g", "y"])
    gt0, gt2 = "{}/{}".format(al_maj, al_maj), "{}/{}".format(al_min, al_min)

    ax3 = fig.add_subplot(gs[2, 0])
    d0, d2 = df_v[df_v["g"] == 0]["y"].to_numpy(), df_v[df_v["g"] == 2]["y"].to_numpy()
    bp3 = ax3.boxplot([d0, d2], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=1.5))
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
    sub_groups = []
    for sp_nm in ("Indica", "Japonica"):
        sub_df = df_v[df_v["subsp"] == sp_nm]
        v0, v2 = sub_df[sub_df["g"] == 0]["y"].to_numpy(), sub_df[sub_df["g"] == 2]["y"].to_numpy()
        if len(v0) >= 5 and len(v2) >= 5: sub_groups.append((sp_nm, v0, v2))
    best_cl = None
    for cl, grp in df_v.groupby("subpop"):
        if cl == "Admixed": continue
        c0, c2 = grp[grp["g"] == 0]["y"].to_numpy(), grp[grp["g"] == 2]["y"].to_numpy()
        if len(c0) >= 5 and len(c2) >= 5 and (best_cl is None or len(c0) + len(c2) > best_cl[3]):
            best_cl = (cl, c0, c2, len(c0) + len(c2))
    if best_cl: sub_groups.append((best_cl[0], best_cl[1], best_cl[2]))

    pos4, dat4, col4, xtk4, xlb4, ptx4 = [], [], [], [], [], []
    xc, ymax4 = 1.0, float(df_v["y"].max())
    for slbl, v0, v2 in sub_groups:
        pos4.extend([xc, xc + 0.68]); dat4.extend([v0, v2]); col4.extend(["#90A4AE", "#2E7D32"])
        xtk4.append(xc + 0.34)
        xlb4.append("{}\n{}:{:.2f}(n={})\n{}:{:.2f}(n={})".format(slbl, gt0, np.mean(v0), len(v0), gt2, np.mean(v2), len(v2)))
        _, pvs = stats.mannwhitneyu(v0, v2, alternative="two-sided")
        ptx4.append((xc + 0.34, "P={}".format(fmt_p(pvs))))
        xc += 2.15
    if dat4:
        bp4 = ax4.boxplot(dat4, positions=pos4, widths=0.48, patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=1.4))
        for pt, col, arr, xp in zip(bp4["boxes"], col4, dat4, pos4):
            pt.set_facecolor(col); pt.set_alpha(0.72)
            ax4.scatter(rng.normal(xp, 0.06, len(arr)), arr, s=6, color="#263238", alpha=0.35, rasterized=True)
        for xp, pt_s in ptx4:
            ax4.text(xp, ymax4 * 1.02, pt_s, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1B365D")
        ax4.set_ylim(float(df_v["y"].min()) - 0.1 * max(1.0, ymax4 - float(df_v["y"].min())), ymax4 * 1.18)
        ax4.set_xticks(xtk4); ax4.set_xticklabels(xlb4, fontsize=7.2, fontweight="bold")
    ax4.set_ylabel(spec["unit"], fontweight="bold")
    ax4.set_title("D. Within-Subspecies / Subpop Validation (No Structure Confounding)", fontsize=9.2, fontweight="bold")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False)

    fig.suptitle("Fig 3. Deep-Dive Validation of Pure-Novel Tier 3 {} ({})".format(spec["qtl_id"], tr), fontsize=12.4, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, hspace=0.48, wspace=0.26)
    fig.savefig(str(pdir / "Fig3_Locus_DeepDive_and_Validation.png"), dpi=300)
    fig.savefig(str(pdir / "Fig3_Locus_DeepDive_and_Validation.pdf"))
    plt.close(fig)

    # 4. Pack Excel: Top local genes (within 50kb) + Extreme High/Low Seed Materials
    gene_rows = []
    with open(gff_path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 9 and p[0] == "Chr{}".format(c) and p[2] == "gene":
                s, e = int(p[3]), int(p[4])
                d = 0 if s <= lbp <= e else min(abs(lbp - s), abs(lbp - e))
                if d <= 50000:
                    ad = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
                    gid = ad.get("ID", "")
                    gene_rows.append({
                        "Verdict": "PASS_Selected" if gid in gids else "Nearby_Gene",
                        "Gene_ID": gid, "Start": s, "End": e, "Strand": p[6],
                        "Dist_to_Lead_kb": round(d / 1000.0, 2),
                        "MSU7_Annotation": ad.get("Note", "").replace("%20", " ").replace("%2C", ","),
                    })
    gene_rows.sort(key=lambda x: x["Dist_to_Lead_kb"])

    acc = df_v.copy()
    acc["Taxa"] = acc.index
    acc["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in acc.index]
    acc["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in acc.index]
    acc["Lead_GT"] = acc["g"].map(lambda v: gt0 if v == 0 else (gt2 if v == 2 else "{}/{}".format(al_maj, al_min)))
    acc["Value"] = acc["y"].round(3)
    hi_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=False).head(15).copy(); hi_s["Group"] = "High_Group"
    lo_s = acc[acc["g"].isin([0, 2])].sort_values("y", ascending=True).head(15).copy(); lo_s["Group"] = "Low_Group"
    seed_rows = pd.concat([hi_s, lo_s], ignore_index=True)[["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"]].to_dict(orient="records")

    build_styled_xlsx(pdir / "{}_Genes_and_Seeds.xlsx".format(spec["qtl_id"]), [
        ("01_Local_Genes_50kb", ["Verdict", "Gene_ID", "Start", "End", "Strand", "Dist_to_Lead_kb", "MSU7_Annotation"], gene_rows),
        ("02_Extreme_High_Low_Seeds", ["Group", "Taxa", "品种名", "Z编号", "subsp", "subpop", "Value", "Lead_GT"], seed_rows),
    ])

    readme = "# {} — {} 纯新 Tier 3 隐藏宝藏专题包\n\n".format(spec["cn"], spec["qtl_id"])
    readme += "- **性状**：`{}`（{}）\n- **主攻位点**：`{}`（Lead SNP: `{}`）\n- **入选依据**：{}\n\n".format(tr, spec["cn"], spec["qtl_id"], lead, spec["summary"])
    readme += "## 核心候选基因\n" + "".join("- **`{}`**：{}\n".format(g[0], g[1].replace("\n", " ")) for g in spec["genes"])
    (pdir / "00_README_专题说明.md").write_text(readme, encoding="utf-8")

    shutil.rmtree(str(tmp_ld), ignore_errors=True)
    print("[Tier3Pack] Built standalone pack:", spec["folder"])


def plot_single_trait_tier3_manhattan(args):
    idx_n, tr, rs, gpath_str, out_png_str, bonf_y, peff_y = args
    xs_o, ys_o, xs_e, ys_e, xs_s, ys_s = [], [], [], [], [], []
    with open(gpath_str) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ib, ip = hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
        for idx, ln in enumerate(fh):
            p = ln.rstrip("\n").split("\t")
            ch = int(p[ic])
            if ch not in CHR_OFFSET:
                continue
            try:
                pv = float(p[ip])
            except Exception:
                continue
            if pv <= 0 or math.isnan(pv):
                continue
            mlog = -math.log10(max(pv, 1e-300))
            if mlog < 2.0 and (idx % 40 != 0):
                continue
            gx = CHR_OFFSET[ch] + int(p[ib])
            if mlog >= bonf_y:
                xs_s.append(gx); ys_s.append(mlog)
            elif ch % 2 == 1:
                xs_o.append(gx); ys_o.append(mlog)
            else:
                xs_e.append(gx); ys_e.append(mlog)

    fig, ax = plt.subplots(figsize=(13.8, 4.4), dpi=220)
    ax.scatter(xs_o, ys_o, s=3.2, c="#3B6998", alpha=0.68, edgecolors="none", rasterized=True, zorder=2)
    ax.scatter(xs_e, ys_e, s=3.2, c="#9CB7D1", alpha=0.68, edgecolors="none", rasterized=True, zorder=2)
    if xs_s:
        ax.scatter(xs_s, ys_s, s=8.5, c="#D35400", alpha=0.88, edgecolors="none", rasterized=True, zorder=3)
    ax.axhline(bonf_y, color="#C0392B", lw=0.9, ls="--", label="Bonferroni (7.91)")
    ax.axhline(peff_y, color="#607D8B", lw=0.8, ls=":", label="M_eff (6.92)")

    ymax = max([bonf_y + 2.5] + ys_s + ys_o + ys_e)
    v_style = {
        "PASS_Selected_Top6_Tier3_Gem": ("#0D47A1", "D", 72, "Top 6 Tier 3 Gem", 9),
        "PLEIOTROPIC_Matches_Tier2_Gem1": ("#00897B", "P", 70, "Pleiotropic Tier 2 #1", 9),
        "PASS_Known_Control_Tier3": ("#C62828", "*", 82, "Known Control (T3)", 8),
        "HOLD_Subpop_or_TE_Caution": ("#E65100", "s", 52, "Caution (T3)", 7),
        "HOLD_Moderate_SingleCampA": ("#FB8C00", "s", 38, "Moderate CampA (T3)", 6),
        "REJECT_Demoted_WARN_InterChrLD": ("#8E24AA", "X", 46, "Demoted InterChrLD", 7),
        "REJECT_Isolated_SingleSNP_Spike": ("#6D4C41", "v", 32, "Isolated Spike", 5),
        "REJECT_Single_MultiLocus_Exploratory": ("#78909C", "o", 18, "CampA=0 Exploratory", 4),
    }
    by_v = defaultdict(list)
    for r in rs:
        by_v[r["Verdict"]].append(r)

    to_label = []
    for vkey, (col, mk, sz, lbl, zo) in v_style.items():
        sub = by_v.get(vkey, [])
        if not sub:
            continue
        pxs = [CHR_OFFSET[int(r["CHR"])] + 0.5 * (int(r["Start"]) + int(r["End"])) for r in sub]
        pys = [float(r["Best_LMM_mlogP"]) for r in sub]
        ax.scatter(pxs, pys, s=sz, marker=mk, c=col, edgecolor="white" if zo >= 6 else "none",
                   lw=0.45, alpha=0.92 if zo >= 6 else 0.55, zorder=zo, label="{} ({})".format(lbl, len(sub)))
        if vkey in ("PASS_Selected_Top6_Tier3_Gem", "PLEIOTROPIC_Matches_Tier2_Gem1", "PASS_Known_Control_Tier3", "HOLD_Subpop_or_TE_Caution"):
            for r, px, py in zip(sub, pxs, pys):
                tag = r["QTL_ID"].replace("QTL_", "")
                if vkey == "PASS_Selected_Top6_Tier3_Gem":
                    tag = "GEM: " + tag
                elif vkey == "PLEIOTROPIC_Matches_Tier2_Gem1":
                    tag = "PLEIO: " + tag
                elif vkey == "PASS_Known_Control_Tier3" and r.get("Known_50kb"):
                    tag = str(r["Known_50kb"]).split(";")[0].split("(")[0] + " (" + tag + ")"
                to_label.append((px, py, tag, col))
        elif vkey == "REJECT_Demoted_WARN_InterChrLD":
            top_w = sorted(zip(sub, pxs, pys), key=lambda z: -z[2])[:2]
            for r, px, py in top_w:
                if py >= 6.0:
                    to_label.append((px, py, "InterChrLD: " + r["QTL_ID"].replace("QTL_", ""), col))

    to_label.sort(key=lambda z: z[0])
    placed = []
    min_dx = 62e6
    min_dy = 0.14 * ymax
    for li, (px, py, tag, col) in enumerate(to_label[:8]):
        tx = max(CHR_OFFSET[1] + 24e6, min(TOTAL_SPAN - 28e6, px))
        ty = min(ymax * 1.15, py + (0.12 + 0.08 * (li % 2)) * ymax)
        for _ in range(12):
            conflict = [b for b in placed if abs(tx - b[0]) < min_dx and abs(ty - b[1]) < min_dy]
            if not conflict:
                break
            b = conflict[0]
            if ty + min_dy <= ymax * 1.24:
                ty = b[1] + min_dy
            elif tx <= b[0] and tx - 32e6 >= CHR_OFFSET[1] + 24e6:
                tx -= 32e6
            elif tx + 32e6 <= TOTAL_SPAN - 28e6:
                tx += 32e6
            else:
                ty = max(py + 0.06 * ymax, b[1] - min_dy)
                break
        placed.append((tx, ty))
        ax.annotate(tag, xy=(px, py), xytext=(tx, ty), fontsize=7.0, fontweight="bold", color=col,
                    ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=col, lw=0.65),
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.7), zorder=10)

    n_tot = len(rs)
    n_ld = len(by_v.get("REJECT_Demoted_WARN_InterChrLD", []))
    n_gem = len(by_v.get("PASS_Selected_Top6_Tier3_Gem", [])) + len(by_v.get("PLEIOTROPIC_Matches_Tier2_Gem1", []))
    ax.set_ylim(0, ymax * 1.38)
    ax.set_xlim(-CHR_GAP * 0.5, TOTAL_SPAN + CHR_GAP * 0.5)
    ax.set_xticks([CHR_CENTER[ch] for ch in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(ch) for ch in range(1, 13)], fontweight="bold", fontsize=8.5)
    ax.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontweight="bold", fontsize=8.8)
    ax.set_title("{:02d}. {} — Tier 3 Audit Overlay (Total Tier3={}, Verified Gem/Pleio={}, Demoted InterChrLD={})".format(
        idx_n, tr, n_tot, n_gem, n_ld), fontsize=10.2, fontweight="bold", pad=6)
    ax.legend(loc="upper right", fontsize=6.6, ncol=2, frameon=True, facecolor="white", framealpha=0.9)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.28)
    plt.tight_layout()
    fig.savefig(out_png_str, dpi=220)
    plt.close(fig)
    return tr


def main():
    pipe = Path("/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    plink_bin = "/public/home/liuzhongpeng/software/plink_1.9/plink"
    bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"
    gff_path = "/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3"
    out_dir = pipe / "output/Stage13_Publication_Synthesis/no_bpea/12_Tier3_All40_Audit_and_Packs"
    out_dir.mkdir(parents=True, exist_ok=True)

    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text())
    bonf_y, peff_y = -math.log10(float(qc["bonf_p"])), -math.log10(float(qc["p_eff"]))

    df_raw = pd.read_csv(out_dir / "tier3_all2257_raw_audit.tsv", sep="\t")
    audit_rows = []
    for _, r in df_raw.iterrows():
        rd = {k: ("" if pd.isna(v) else v) for k, v in r.to_dict().items()}
        v, reason = classify_tier3_qtl(rd)
        rd["Verdict"] = v
        rd["Audit_Reason"] = reason
        audit_rows.append(rd)

    v_prio = {
        "PASS_Selected_Top6_Tier3_Gem": 0, "PLEIOTROPIC_Matches_Tier2_Gem1": 1, "PASS_Known_Control_Tier3": 2,
        "HOLD_Subpop_or_TE_Caution": 3, "HOLD_Moderate_SingleCampA": 4, "REJECT_Demoted_WARN_InterChrLD": 5,
        "REJECT_Isolated_SingleSNP_Spike": 6, "REJECT_Single_MultiLocus_Exploratory": 7,
    }
    audit_rows.sort(key=lambda x: (v_prio.get(x["Verdict"], 9), -float(x["Best_LMM_mlogP"])))

    # 1. Master Scorecard
    build_master_scorecard(audit_rows, out_dir)
    print("[Tier3] Master Scorecard saved.")

    # 2. All 40 traits summary & per-trait TSVs
    ov = pd.read_csv(pipe / "output/Stage13_Publication_Synthesis/no_bpea/05_Integrated_Tables_and_Excel/00_All40_Traits_Overview.tsv", sep="\t")
    by_tr = defaultdict(list)
    for r in audit_rows: by_tr[r["Trait"]].append(r)

    per_dir = out_dir / "01_All40_Traits_Tier3_PerTrait_Tables"
    per_dir.mkdir(exist_ok=True)
    s1_40 = []
    for _, tr_r in ov.iterrows():
        tr = tr_r["Trait"]
        idx_n = int(tr_r["序号"])
        rs = by_tr.get(tr, [])
        pd.DataFrame(rs).to_csv(per_dir / "{:02d}_{}_Tier3_Audited.tsv".format(idx_n, tr), sep="\t", index=False)
        n_sel = sum(1 for x in rs if x["Verdict"] == "PASS_Selected_Top6_Tier3_Gem")
        n_ple = sum(1 for x in rs if x["Verdict"] == "PLEIOTROPIC_Matches_Tier2_Gem1")
        n_kn = sum(1 for x in rs if x["Verdict"] == "PASS_Known_Control_Tier3")
        n_hold = sum(1 for x in rs if x["Verdict"].startswith("HOLD"))
        n_ld = sum(1 for x in rs if x["Verdict"] == "REJECT_Demoted_WARN_InterChrLD")
        n_ml = sum(1 for x in rs if x["Verdict"] == "REJECT_Single_MultiLocus_Exploratory")
        best_q = max(rs, key=lambda x: float(x["Best_LMM_mlogP"])) if rs else None
        s1_40.append({
            "序号": idx_n, "Trait": tr, "中文性状名": tr_r["中文性状名"], "生物学分类": tr_r["生物学分类"],
            "表型类型": "多年多点BLUP" if "BLUP" in tr else "单年单点",
            "Tier3_总数": len(rs), "严选Top6宝藏": n_sel, "多效复现Tier2": n_ple,
            "已知对照": n_kn, "次级观察": n_hold, "跨染色体降级": n_ld, "单多基因座探索": n_ml,
            "最强Tier3_QTL": "{} (LMM={}, n5={}, QC={})".format(best_q["QTL_ID"], best_q["Best_LMM_mlogP"], best_q["n1e5_GEMMA"], best_q["QC_Flag"]) if best_q else "无",
            "Verdict": "PASS_Selected" if n_sel > 0 else ("PLEIOTROPIC" if n_ple > 0 else ("HOLD" if n_hold > 0 else "")),
        })

    c1 = ["序号", "Trait", "中文性状名", "生物学分类", "表型类型", "Tier3_总数", "严选Top6宝藏",
          "多效复现Tier2", "已知对照", "次级观察", "跨染色体降级", "单多基因座探索", "最强Tier3_QTL"]
    c2 = ["Verdict", "Trait", "CN_Name", "Category", "QTL_ID", "CHR", "Start", "End", "Best_GEMMA_SNP",
          "Best_LMM_mlogP", "GEMMA_P", "rMVP_P", "n1e5_GEMMA", "n1e4_GEMMA", "CampA", "CampB",
          "QC_Flag", "Max_InterChr_r2", "Known_50kb", "Audit_Reason"]
    s2_top = [r for r in audit_rows if not r["Verdict"].startswith("REJECT")]
    s4_warn = [r for r in audit_rows if r["Verdict"] == "REJECT_Demoted_WARN_InterChrLD"]

    build_styled_xlsx(out_dir / "Tier3_All40Traits_2257QTLs_Strict_Audit.xlsx", [
        ("01_All40_Traits_Tier3_Summary", c1, s1_40),
        ("02_Top_Tier3_Gems_and_Watchlist", c2, s2_top),
        ("03_All2257_Tier3_QTLs_Audited", c2, audit_rows),
        ("04_Demoted_WARN_InterChrLD_144", c2, s4_warn),
    ])
    pd.DataFrame(s1_40).to_csv(out_dir / "All40_Traits_Tier3_Summary.tsv", sep="\t", index=False)
    pd.DataFrame(audit_rows)[c2].to_csv(out_dir / "All2257_Tier3_QTLs_Audited.tsv", sep="\t", index=False)
    print("[Tier3] 4-Sheet Excel, Master TSV & 40 per-trait TSVs saved.")

    # 3. Generate Tier-3-Annotated GEMMA LMM Manhattans for ALL 40 traits in parallel
    man_dir = out_dir / "03_All40_Traits_Tier3_Manhattans"
    man_dir.mkdir(exist_ok=True)
    tasks = []
    for _, tr_r in ov.iterrows():
        tr = tr_r["Trait"]
        idx_n = int(tr_r["序号"])
        gpath = pipe / "output/Stage04_SingleLocus_LMM/std/gemma_lmm.{}.gwas.tsv".format(tr)
        out_png = man_dir / "{:02d}_{}_Tier3_Manhattan.png".format(idx_n, tr)
        tasks.append((idx_n, tr, by_tr.get(tr, []), str(gpath), str(out_png), bonf_y, peff_y))
    with ProcessPoolExecutor(max_workers=8) as ex:
        done_trs = list(ex.map(plot_single_trait_tier3_manhattan, tasks))
    print("[Tier3] Generated {} per-trait Tier 3 Manhattans.".format(len(done_trs)))

    # 4. Build Top 6 Pure-Novel Tier 3 Standalone Packs
    phe_idx = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t").set_index("Taxa")
    meta_idx = pd.read_csv("/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv", sep="\t").set_index("Taxa")
    subpop_df = pd.read_csv(pipe / "output/Stage03_StructureLD/admixture/sample_subpop.tsv", sep="\t").set_index("Sample")
    pack_root = out_dir / "02_Tier3_Top6_PureNovel_Gems_Packs"
    pack_root.mkdir(exist_ok=True)
    for sp in TOP6_PACKS:
        build_standalone_pack(sp, pipe, plink_bin, bfile, gff_path, phe_idx, meta_idx, subpop_df, bonf_y, peff_y, pack_root)

    print("[Tier3] ALL DONE IN:", out_dir)


if __name__ == "__main__":
    main()
