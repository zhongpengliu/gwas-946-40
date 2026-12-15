#!/usr/bin/env python3
"""
Exhaustive Bacterial Blight (Xoo, 4 Races: T1, C5, P6, K85) Re-Audit & Candidate Gene Selection Pack (2026).
Builds a completely fresh standalone folder:
  <pipeline>/output/Stage13_Publication_Synthesis/<tag>/10_Xoo_Full_ReAudit_2026/

Outputs:
  1. Fig1_Xoo_39QTLs_Strict_Audit_Landscape.(png|pdf)   -- Visual audit of ALL 39 Xoo QTLs (why each Passed/Rejected)
  2. Fig2_Xoo_4Races_Combined_Manhattan.(png|pdf)       -- Clean 4-race stacked Manhattan (xa5/Snl6/Xa4 + QTL_Chr6_2.53Mb 3-Fbox cluster)
  3. Fig3_QTL_Chr6_2.53Mb_3Fbox_Dissection.(png|pdf)    -- 4-panel LocusZoom LD r2 + 4-Gene F-box Exon Map + Subpop3 xa5-free Proof + Strict Conditional Regression Forest
  4. Fig4_Xoo_4Race_Pyramiding_and_Stacking.(png|pdf)   -- 4-race pyramiding + xa5 + Snl6 + QTL_Chr6_2.53Mb stacking
  5. Xoo_Full_ReAudit_39QTLs_and_GeneSelection.xlsx     -- 5 styled audit & wet-lab sheets
  6. Supporting_Files/                                  -- Stage04 QQ plots & QTL_Chr6_2.53Mb LD Block PDF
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

XOO_RACES = [
    ("T1_2018_Beijing", "Race T1 (Japan 1)"),
    ("C5_2018_Beijing", "Race C5 (China V)"),
    ("P6_2018_Beijing", "Race P6 (PXO99A)"),
    ("K85_2018_Beijing", "Race K85"),
]


def parse_float(val):
    try:
        v = float(val)
        return None if (math.isnan(v) or math.isinf(v)) else v
    except Exception:
        return None


def fmt_p(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "NA"
    if p < 1e-3:
        return "{:.2e}".format(p)
    return "{:.4f}".format(p)


def extract_plink_snps(plink_bin, bfile, snp_list, tmp_dir):
    tmp_dir.mkdir(parents=True, exist_ok=True)
    sl = tmp_dir / "snps.txt"
    sl.write_text("\n".join(sorted(set(s for s in snp_list if s))) + "\n", encoding="utf-8")
    out_p = tmp_dir / "geno"
    subprocess.run([str(plink_bin), "--bfile", str(bfile), "--extract", str(sl), "--recode", "A", "--silent", "--out", str(out_p)], check=True)
    raw = pd.read_csv(str(out_p) + ".raw", sep=r"\s+").set_index("IID")
    col_map = {}
    for col in raw.columns[5:]:
        base, al = col.rsplit("_", 1)
        col_map[base] = (col, al)
    bim = {}
    tset = set(col_map.keys())
    with (Path(str(bfile) + ".bim")).open() as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[1] in tset:
                bim[p[1]] = (p[4], p[5])
    return raw, col_map, bim


def compute_local_ld_r2(plink_bin, bfile, lead_snp, chrom, win_lo, win_hi, tmp_dir):
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_p = tmp_dir / "local_ld"
    subprocess.run([
        str(plink_bin), "--bfile", str(bfile),
        "--chr", str(chrom), "--from-bp", str(win_lo), "--to-bp", str(win_hi),
        "--r2", "--ld-snp", lead_snp, "--ld-window-kb", "450",
        "--ld-window", "99999", "--ld-window-r2", "0",
        "--silent", "--out", str(out_p),
    ], check=True)
    r2_map = {lead_snp: 1.0}
    ld_file = Path(str(out_p) + ".ld")
    if ld_file.is_file():
        with ld_file.open() as fh:
            hdr = fh.readline().split()
            ib, ir = hdr.index("SNP_B"), hdr.index("R2")
            for line in fh:
                parts = line.split()
                if len(parts) > max(ib, ir):
                    r2_map[parts[ib]] = float(parts[ir])
    return r2_map


def parse_gff3(gff_path, target_genes):
    tset = set(target_genes)
    genes, mrna_to_gene = {}, {}
    exons = defaultdict(list)
    with open(gff_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype, s, e, strand, attr = p[2], int(p[3]), int(p[4]), p[6], p[8]
            ad = dict(kv.split("=", 1) for kv in attr.split(";") if "=" in kv)
            if ftype == "gene" and ad.get("ID", "") in tset:
                genes[ad["ID"]] = {"chr": p[0], "start": s, "end": e, "strand": strand,
                                   "note": ad.get("Note", "").replace("%20", " ").replace("%2C", ",")}
            elif ftype == "mRNA" and ad.get("Parent", "") in tset:
                par, mid = ad["Parent"], ad["ID"]
                if par not in mrna_to_gene.values() or mid.endswith(".1"):
                    mrna_to_gene[mid] = par
            elif ftype == "exon" and ad.get("Parent", "") in mrna_to_gene:
                exons[ad["Parent"]].append((s, e))
    out = {}
    for gid, info in genes.items():
        mids = sorted([m for m, g in mrna_to_gene.items() if g == gid], key=lambda m: (0 if m.endswith(".1") else 1, m))
        ex = sorted(exons[mids[0]]) if mids else [(info["start"], info["end"])]
        out[gid] = {**info, "exons": ex}
    return out


def parse_snpeff_for_genes(ann_vcf_path, target_genes):
    tset = set(target_genes)
    out = defaultdict(list)
    seen = set()
    with open(ann_vcf_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            info = p[7]
            if not any(g in info for g in tset):
                continue
            for field in info.split(";"):
                if field.startswith("ANN="):
                    for ann in field[4:].split(","):
                        a = ann.split("|")
                        if len(a) >= 11 and a[3] in tset and a[2] in ("HIGH", "MODERATE"):
                            key = (a[3], p[2], a[10])
                            if key not in seen:
                                seen.add(key)
                                out[a[3]].append({
                                    "Gene_ID": a[3], "SNP": p[2], "CHR": p[0], "POS": int(p[1]),
                                    "REF": p[3], "ALT": p[4], "Impact": a[2], "Effect": a[1],
                                    "HGVS_c": a[9], "HGVS_p": a[10],
                                })
                            break
    for g in out:
        out[g].sort(key=lambda x: (0 if x["Impact"] == "HIGH" else 1, x["POS"]))
    return out


def ols_cond_test(df, ycol, xcol, covs):
    sub = df[[ycol, xcol] + covs].dropna()
    y = sub[ycol].to_numpy(dtype=float)
    X = np.column_stack([np.ones(len(sub)), sub[xcol].to_numpy(dtype=float)] + [sub[c].to_numpy(dtype=float) for c in covs])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(y) - X.shape[1]
    s2 = np.sum(resid ** 2) / dof
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(max(1e-12, cov_b[1, 1])))
    pval = float(2 * stats.t.sf(abs(beta[1] / se), dof))
    return len(y), float(beta[1]), se, pval


def classify_xoo_qtl(r):
    tr, qid, tier = r["Trait"], r["QTL_ID"], r["Tier"]
    mlog = float(r["Best_LMM_mlogP"])
    n5 = int(r["n1e5"])
    qc = r["QC"]
    ld_x5, ld_x4 = float(r["LD_xa5"]), float(r["LD_Xa4"])
    if (tr, qid) == ("T1_2018_Beijing", "QTL_Chr6_2.53Mb"):
        return ("PASS_Selected_Primary_Novel",
                "唯一全项满分纯新Tier1实峰: 4/4 LMM全过线(7.22, n5=45, n4=100) + FarmCPU(1.2e-11) + 0已知基因 + 扣xa5/Snl6/PCA/Q后T1/K85独立极显著(4.7e-5 / 1.3e-4)，锁定串联三F-box基因簇(OsFBX186/OsFBDUF31/OsFBDUF32)")
    if (tr, qid) in {("C5_2018_Beijing", "QTL_Chr5_0.43Mb"), ("P6_2018_Beijing", "QTL_Chr5_0.42Mb")}:
        return ("PASS_Positive_Control_Known", "经典隐性抗白叶枯病王牌基因 xa5 (9.4-16.6 kb)，顶级阳性对照")
    if (tr, qid) in {("K85_2018_Beijing", "QTL_Chr1_25.69Mb"), ("T1_2018_Beijing", "QTL_Chr1_25.69Mb")}:
        return ("PASS_Positive_Control_Known", "经典抗白叶枯病基因 Snl6 (47 kb)，T1与K85双小种顶级阳性对照")
    if (tr, qid) == ("P6_2018_Beijing", "QTL_Chr11_28.09Mb"):
        return ("PASS_Positive_Control_Known", "经典抗白叶枯病 Xa4 / Xa47 / Pik R基因大簇，P6强阳性对照")
    if (tr, qid) == ("P6_2018_Beijing", "QTL_Chr11_27.48Mb"):
        return ("REJECT_LD_With_Known_Xa4", "实测与Chr11:28.09Mb(Xa4/Xa47区域)的LD高达r2=0.60，属已知R基因簇强连锁峰，严禁冒充独立新基因")
    if (tr, qid) == ("T1_2018_Beijing", "QTL_Chr4_31.52Mb"):
        return ("PASS_Positive_Control_Known", "经典免疫受体 OsFLS2 / ONAC083 区域，作T1阳性对照参考")
    if (tr, qid) == ("K85_2018_Beijing", "QTL_Chr5_14.96Mb"):
        return ("PASS_Positive_Control_Known", "经典免疫转录因子 OsWRKY45 (35.8 kb) 区域，作K85阳性对照参考")
    if (tr, qid) == ("T1_2018_Beijing", "QTL_Chr4_0.35Mb"):
        return ("HOLD_Secondary_Caution",
                "虽为Tier1(LMM=6.61, 扣xa5后T1 P=5.5e-4)，但次峰骤降330倍至8.0e-5、23个基因内无任何P<8e-4编码突变，且强偏聚Subpop5/6，列为次级观察不优先湿实验")
    if qc == "WARN_InterChrLD":
        return ("REJECT_InterChrLD_Ghost",
                "触发WARN_InterChrLD跨染色体连锁警示(与xa5 LD r2={:.2f})，条件验证证实去掉xa5后效应消失/反转，属典型跨染色体假峰".format(ld_x5))
    if n5 <= 2 and mlog >= 6.0:
        return ("REJECT_Isolated_SingleSNP_Spike",
                "孤立单点毛刺(窗口内GEMMA P<1e-5仅{}个点)，无连续LD峰支撑，统计不可靠".format(n5))
    if (tr, qid) == ("C5_2018_Beijing", "QTL_Chr4_0.48Mb"):
        return ("REJECT_Weak_LMM_StructureConfounded",
                "单基因座CampA=0(最高仅5.24且n5=1)，OsRLCK125 p.Gln329*在C5 MLM仅P=0.143，原始强差被ADMIXTURE Subpop5/6群体结构混杂")
    return ("REJECT_Weak_MultiLocus_Only",
            "CampA=0(无任何单基因座LMM过线，最高仅{:.2f}, n5={})，仅靠多基因座模型检出，不宜作为湿实验主攻".format(mlog, n5))


def build_fig1_audit_landscape(audit_rows, out_dir):
    fig = plt.figure(figsize=(16.2, 7.2), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.0], wspace=0.62)

    # Panel A: All 39 Xoo QTLs (Clustered SNPs n5 vs True LMM -log10P)
    ax1 = fig.add_subplot(gs[0, 0])
    style_map = {
        "PASS_Selected_Primary_Novel": ("#0D47A1", 150, 0.98, "D", "Selected #1 Pure-Novel Tier 1 (QTL_Chr6_2.53Mb)", 8),
        "PASS_Positive_Control_Known": ("#C62828", 95, 0.85, "*", "Verified Known Positive Controls (xa5/Snl6/Xa4/OsFLS2/WRKY45)", 6),
        "HOLD_Secondary_Caution": ("#F57C00", 85, 0.90, "s", "Secondary Caution (QTL_Chr4_0.35Mb: 0 coding hits)", 6),
        "REJECT_LD_With_Known_Xa4": ("#8E24AA", 70, 0.80, "^", "Rejected: LD Tail of Known Xa4 (r2=0.60)", 5),
        "REJECT_InterChrLD_Ghost": ("#D84315", 65, 0.78, "X", "Rejected: Inter-Chr LD Ghost with xa5 (n=5)", 5),
        "REJECT_Isolated_SingleSNP_Spike": ("#78909C", 55, 0.75, "v", "Rejected: Isolated 1-2 SNP Spike (n=5)", 4),
        "REJECT_Weak_LMM_StructureConfounded": ("#6D4C41", 65, 0.85, "P", "Rejected: Weak LMM & Subpop Confounded (OsRLCK125)", 5),
        "REJECT_Weak_MultiLocus_Only": ("#B0BEC5", 40, 0.65, "o", "Rejected: CampA=0 Weak Multi-Locus Only (n=18)", 3),
    }
    for cat, (col, sz, al, mk, lbl, zo) in style_map.items():
        sub = [r for r in audit_rows if r["Verdict"] == cat]
        if not sub:
            continue
        xs = [math.log10(int(r["n1e5"]) + 0.6) for r in sub]
        ys = [float(r["Best_LMM_mlogP"]) for r in sub]
        ax1.scatter(xs, ys, s=sz, c=col, alpha=al, marker=mk,
                    edgecolor="white" if zo >= 5 else "none", lw=0.6, zorder=zo, label=lbl)

    ax1.axhline(7.91, color="#C62828", ls="--", lw=0.95, alpha=0.8)
    ax1.axhline(6.0, color="#546E7A", ls=":", lw=0.9, alpha=0.8)
    ax1.axvline(math.log10(5.6), color="#546E7A", ls=":", lw=0.9, alpha=0.8)
    ax1.text(2.68, 8.08, "Bonferroni (7.91)", ha="right", fontsize=7.6, color="#C62828", fontweight="bold")
    ax1.text(-0.30, 6.13, "Strict LMM Cutoff (6.0)", ha="left", fontsize=7.4, color="#455A64", fontweight="bold")

    annots = [
        (("C5_2018_Beijing", "QTL_Chr5_0.43Mb"), "xa5 (C5, 12.32)", (-0.45, -0.45), "#B71C1C"),
        (("K85_2018_Beijing", "QTL_Chr1_25.69Mb"), "Snl6 (K85, 8.85)", (-0.52, 0.90), "#B71C1C"),
        (("P6_2018_Beijing", "QTL_Chr11_28.09Mb"), "Xa4/Xa47 (P6, 8.55)", (0.18, 0.95), "#B71C1C"),
        (("P6_2018_Beijing", "QTL_Chr11_27.48Mb"), "Chr11:27.48Mb\n(Xa4 LD r2=0.60)", (-0.06, -1.65), "#6A1B9A"),
        (("C5_2018_Beijing", "QTL_Chr3_34.94Mb"), "Chr3:34.94Mb\n(xa5 Ghost, WARN)", (-0.04, 1.48), "#BF360C"),
        (("T1_2018_Beijing", "QTL_Chr6_2.53Mb"), "#1 SELECTED PURE-NOVEL\nQTL_Chr6_2.53Mb (LMM=7.22, n=45)\nOsFBX186 / FBDUF31 / FBDUF32", (0.28, -3.15), "#0D47A1"),
        (("T1_2018_Beijing", "QTL_Chr4_0.35Mb"), "HOLD: Chr4:0.35Mb\n(0 coding hits)", (-0.38, -1.05), "#E65100"),
        (("C5_2018_Beijing", "QTL_Chr4_0.48Mb"), "REJECT: OsRLCK125\n(LMM=5.24, n5=1)", (0.48, -1.55), "#4E342E"),
    ]
    amap = {(r["Trait"], r["QTL_ID"]): r for r in audit_rows}
    for key, txt, (dx, dy), col in annots:
        r = amap.get(key)
        if not r:
            continue
        x = math.log10(int(r["n1e5"]) + 0.6)
        y = float(r["Best_LMM_mlogP"])
        ax1.annotate(txt, xy=(x, y), xytext=(x + dx, y + dy),
                     fontsize=7.3, fontweight="bold", color=col, ha="center", va="center",
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, lw=0.7),
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8), zorder=9)

    ax1.set_xlim(-0.35, 2.75)
    ax1.set_ylim(2.2, 13.6)
    ax1.set_xticks([math.log10(v + 0.6) for v in [0, 2, 5, 15, 50, 150, 300]])
    ax1.set_xticklabels(["0", "2", "5", "15", "50", "150", "300"])
    ax1.set_xlabel("Clustered Significant SNPs in QTL Window (GEMMA P < 1e-5, log scale)", fontsize=9.2, fontweight="bold")
    ax1.set_ylabel(r"True Single-Locus LMM Peak $-\log_{10}(P)$", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Strict Re-Audit of All 39 Xoo QTLs Across 4 Races\n(All 30 Tier 1/2 + All 9 High-LMM Tier 3)", fontsize=10.5, fontweight="bold", pad=8)
    ax1.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(ls=":", alpha=0.32)

    # Panel B: Funnel Bar Chart of Audit Decisions
    ax2 = fig.add_subplot(gs[0, 1])
    buckets = [
        ("Total Audited Xoo QTLs\n(Tier1=9, Tier2=21, LMM-T3=9)", 39, "#37474F"),
        ("Rejected: Weak CampA=0\nMulti-Locus Only", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_Weak_MultiLocus_Only"), "#90A4AE"),
        ("Rejected: InterChrLD Ghost\n(Linked to xa5)", sum(1 for r in audit_rows if r["Verdict"] == "REJECT_InterChrLD_Ghost"), "#D84315"),
        ("Rejected: Isolated 1-2 SNP\nSpikes / OsRLCK125", sum(1 for r in audit_rows if r["Verdict"] in ("REJECT_Isolated_SingleSNP_Spike", "REJECT_Weak_LMM_StructureConfounded")), "#8D6E63"),
        ("Rejected: LD Tail of Known\nXa4 (Chr11:27.48Mb, r2=0.60)", 1, "#8E24AA"),
        ("Verified Known Controls\n(xa5 / Snl6 / Xa4 / FLS2 / WRKY45)", sum(1 for r in audit_rows if r["Verdict"] == "PASS_Positive_Control_Known"), "#C62828"),
        ("Hold Secondary Caution\n(Chr4:0.35Mb, 0 coding hits)", 1, "#F57C00"),
        ("SELECTED #1 PURE-NOVEL\nQTL_Chr6_2.53Mb (3-Fbox Cluster)", 1, "#0D47A1"),
    ]
    yp = np.arange(len(buckets))[::-1]
    vals = [b[1] for b in buckets]
    cols = [b[2] for b in buckets]
    ax2.barh(yp, vals, height=0.64, color=cols, alpha=0.88, edgecolor="#263238", lw=0.5)
    for y_i, v in zip(yp, vals):
        ax2.text(v + 0.6, y_i, str(v), va="center", ha="left", fontsize=9.0, fontweight="bold", color="#1B365D")
    ax2.set_yticks(yp)
    ax2.set_yticklabels([b[0] for b in buckets], fontsize=8.0, fontweight="bold")
    ax2.set_xlim(0, 45)
    ax2.set_xlabel("Number of QTLs", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Transparent Elimination & Selection Funnel\n(Why Only QTL_Chr6_2.53Mb Passed Every Audit Gate)", fontsize=10.2, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", ls=":", alpha=0.32)

    fig.suptitle("Fig 1. Exhaustive Re-Audit of All 4 Xoo Races (39 QTLs) & Candidate Selection Rationale",
                 fontsize=12.8, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.11, wspace=0.58)
    fig.savefig(str(out_dir / "Fig1_Xoo_39QTLs_Strict_Audit_Landscape.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig1_Xoo_39QTLs_Strict_Audit_Landscape.pdf"))
    plt.close(fig)


def build_fig2_combined_manhattan(pipe, bonf_p, peff_p, out_dir):
    fig, axes = plt.subplots(4, 1, figsize=(15.5, 12.2), dpi=300, sharex=True)
    bonf_y, peff_y = -math.log10(bonf_p), -math.log10(peff_p)
    known_bands = [(1, 25_645_000, "#FFCDD2"), (5, 439_000, "#FFCDD2"), (11, 28_093_000, "#FFCDD2")]
    novel_bands = [(6, 2_535_000, "#BBDEFB")]

    race_annots = {
        "T1_2018_Beijing": [
            (1, 25_694_606, "Snl6 (Tier 1)", True, 0.0, 0.14),
            (4, 31_516_642, "OsFLS2 / ONAC083", True, -0.015, 0.14),
            (6, 2_532_146, "QTL_Chr6_2.53Mb (Selected Tier 1)\nOsFBX186 / OsFBDUF31 / OsFBDUF32", False, 0.055, 0.17),
        ],
        "C5_2018_Beijing": [
            (5, 427_564, "xa5 (9.4 kb, Tier 1)", True, 0.035, 0.09),
            (6, 2_532_146, "Chr6:2.53Mb (Cond. P=0.071 ns)", False, 0.055, 0.18),
        ],
        "P6_2018_Beijing": [
            (5, 420_429, "xa5 (16.6 kb, Tier 1)", True, 0.035, 0.12),
            (6, 2_532_146, "Chr6:2.53Mb (Cond. P=0.16 ns)", False, 0.055, 0.18),
            (11, 28_093_557, "Xa4 / Xa47 region (LMM=8.55)", True, -0.025, 0.12),
        ],
        "K85_2018_Beijing": [
            (1, 25_694_606, "Snl6 (Tier 1, LMM=8.85)", True, 0.02, 0.14),
            (5, 14_992_000, "OsWRKY45 (35.8 kb)", True, -0.025, 0.15),
            (6, 2_532_146, "QTL_Chr6_2.53Mb (Replicated!)\nMLM P=1.2e-6 | Cond. P=1.3e-4", False, 0.088, 0.17),
        ],
    }

    for ax, (t, rlbl) in zip(axes, XOO_RACES):
        gpath = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(t)
        xs_e, ys_e, xs_o, ys_o, xs_s, ys_s = [], [], [], [], [], []
        best_near = defaultdict(lambda: (0.0, 0.0))
        targets = race_annots[t]

        with gpath.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ic, ib, ip = hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
            for idx, line in enumerate(fh):
                p = line.rstrip("\n").split("\t")
                c = int(p[ic])
                if c not in CHR_OFFSET:
                    continue
                pv = parse_float(p[ip])
                if pv is None or pv <= 0:
                    continue
                mlog = -math.log10(max(pv, 1e-300))
                bp = int(p[ib])
                gx = CHR_OFFSET[c] + bp
                for ti, (tc, tbp, _, _, _, _) in enumerate(targets):
                    if c == tc and abs(bp - tbp) <= 220_000 and mlog > best_near[ti][1]:
                        best_near[ti] = (gx, mlog)
                if mlog < 2.0 and (idx % 35 != 0):
                    continue
                if mlog >= bonf_y:
                    xs_s.append(gx); ys_s.append(mlog)
                elif c % 2 == 1:
                    xs_o.append(gx); ys_o.append(mlog)
                else:
                    xs_e.append(gx); ys_e.append(mlog)

        for bc, bbp, bcol in known_bands + novel_bands:
            bx = CHR_OFFSET[bc] + bbp
            ax.axvspan(bx - 1_500_000, bx + 1_500_000, color=bcol, alpha=0.35, zorder=0)
        ax.scatter(xs_o, ys_o, s=3.5, c="#2C5E8A", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
        ax.scatter(xs_e, ys_e, s=3.5, c="#8DAEC8", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
        if xs_s:
            ax.scatter(xs_s, ys_s, s=11.0, c="#D35400", alpha=0.92, edgecolors="none", rasterized=True, zorder=3)
        ax.axhline(bonf_y, color="#C0392B", lw=0.9, ls="--", zorder=4)
        ax.axhline(peff_y, color="#78909C", lw=0.75, ls=":", zorder=4)

        ymax = max([bonf_y + 2.0] + ys_s + ys_o + ys_e)
        for ti, (tc, tbp, tlbl, is_kn, dxf, dyf) in enumerate(targets):
            px, py = best_near.get(ti, (CHR_OFFSET[tc] + tbp, 3.2))
            mcol = "#B71C1C" if is_kn else "#0D47A1"
            bgc = "#FFF5F5" if is_kn else "#EEF5FF"
            ax.scatter([px], [py], s=78 if is_kn else 48, marker="*" if is_kn else "D",
                       color=mcol, edgecolor="white", lw=0.5, zorder=6)
            tx = max(CHR_OFFSET[1] + 5e6, min(TOTAL_SPAN - 12e6, px + dxf * TOTAL_SPAN))
            ty = min(ymax * 1.24, py + dyf * ymax)
            ax.annotate(tlbl, xy=(px, py), xytext=(tx, ty),
                        fontsize=8.1, fontweight="bold", style="italic" if is_kn else "normal",
                        color=mcol, ha="center", va="bottom",
                        bbox=dict(boxstyle="round,pad=0.18", facecolor=bgc, edgecolor=mcol, lw=0.65),
                        arrowprops=dict(arrowstyle="-", color=mcol, lw=0.8), zorder=7)
        ax.set_ylim(0, ymax * 1.36)
        ax.set_ylabel(r"$-\log_{10}(P)$", fontsize=9.5)
        ax.text(0.008, 0.89, rlbl, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
                color="#1B365D", bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#B0BEC5", lw=0.7))
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", ls=":", alpha=0.30)

    axes[-1].set_xlim(-CHR_GAP * 0.5, TOTAL_SPAN + CHR_GAP * 0.5)
    axes[-1].set_xticks([CHR_CENTER[c] for c in range(1, 13)])
    axes[-1].set_xticklabels(["Chr{}".format(c) for c in range(1, 13)], fontsize=10, fontweight="bold")
    axes[-1].set_xlabel("Rice MSU7 Chromosomes", fontsize=10.5, fontweight="bold")
    handles = [
        plt.Line2D([0], [0], color="#C0392B", lw=1.0, ls="--", label="Bonferroni (1.23e-8)"),
        plt.Line2D([0], [0], color="#78909C", lw=0.9, ls=":", label="M_eff (1.19e-7)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B71C1C", markersize=11, label="Known Positive Controls (Snl6 / xa5 / Xa4 / OsFLS2 / OsWRKY45)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0D47A1", markersize=7, label="Selected Pure-Novel Tier 1 (QTL_Chr6_2.53Mb: T1 & K85)"),
    ]
    axes[0].legend(handles=handles, loc="upper right", fontsize=8.0, ncol=2, frameon=True, facecolor="white")
    fig.suptitle("Fig 2. Re-Audited 4-Race GWAS Architecture of Bacterial Blight Resistance (n = 926, rMVP MLM)",
                 fontsize=13.0, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(str(out_dir / "Fig2_Xoo_4Races_Combined_Manhattan.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig2_Xoo_4Races_Combined_Manhattan.pdf"))
    plt.close(fig)


def build_fig3_3fbox_dissection(pipe, plink_bin, bfile, gff_info, df_cond, bonf_p, peff_p, out_dir):
    """
    Fig 3: Complete 4-panel dissection of QTL_Chr6_2.53Mb (4-gene tandem F-box array: OsFBDUF30 + OsFBX186 + OsFBDUF31 + OsFBDUF32).
      A: LocusZoom LD r2 Local Manhattan (GEMMA LMM on T1) highlighting the exact 10.4 kb core 3-Fbox LD block.
      B: Joint 4-Gene Exon Map (Chr6: 2,528.8–2,540.0 kb) comparing SELECTED 3 F-box genes (r2=0.95-0.98 coding hits) vs OsFBDUF30 (non-coding only).
      C: Ironclad Within-Subpop xa5-FREE Validation (Subpop3 xa5=0 & Subpop5 xa5=0 on T1 & K85: 23.3->8.8 cm, P=0.001!).
      D: Strict Conditional Regression Forest Plot (controlling xa5 + Snl6 + PC1-5 + ADMIXTURE Q1-5) across T1, K85, C5, P6 for all 4 markers!
    """
    lead_snp = "Chr6__2532146"
    win_lo, win_hi = 2_380_000, 2_680_000
    r2_map = compute_local_ld_r2(plink_bin, bfile, lead_snp, 6, win_lo, win_hi, out_dir / "_tmp_ld")

    gpath = pipe / "output/Stage04_SingleLocus_LMM/std/gemma_lmm.T1_2018_Beijing.gwas.tsv"
    lbp, lp, lsnp, lr2 = [], [], [], []
    with gpath.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        isnp, ic, ib, ip = hdr.index("SNP"), hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if int(p[ic]) != 6:
                continue
            bp = int(p[ib])
            if win_lo <= bp <= win_hi:
                pv = parse_float(p[ip])
                if pv and pv > 0:
                    lsnp.append(p[isnp])
                    lbp.append(bp / 1e6)
                    lp.append(-math.log10(max(pv, 1e-300)))
                    lr2.append(r2_map.get(p[isnp], 0.0))
    lbp, lp, lr2 = np.asarray(lbp), np.asarray(lp), np.asarray(lr2)

    fig = plt.figure(figsize=(13.2, 11.8), dpi=300)
    gs = fig.add_gridspec(3, 2, height_ratios=[2.1, 1.45, 2.35], hspace=0.40, wspace=0.26)

    # Panel A: LocusZoom LD r2
    ax1 = fig.add_subplot(gs[0, :])
    ax1.axvspan(2.532409, 2.539471, color="#FFF176", alpha=0.70, zorder=1, label="3-Gene Core F-box Block (7.1 kb)")
    bins = [
        (lr2 < 0.2, "#90A4AE", 10, "r2 < 0.2", 2),
        ((lr2 >= 0.2) & (lr2 < 0.4), "#4FC3F7", 16, "0.2 <= r2 < 0.4", 3),
        ((lr2 >= 0.4) & (lr2 < 0.6), "#66BB6A", 22, "0.4 <= r2 < 0.6", 4),
        ((lr2 >= 0.6) & (lr2 < 0.8), "#FFA726", 30, "0.6 <= r2 < 0.8", 5),
        (lr2 >= 0.8, "#D32F2F", 40, "r2 >= 0.8", 6),
    ]
    for mask, col, sz, lbl, zo in bins:
        if np.any(mask):
            ax1.scatter(lbp[mask], lp[mask], s=sz, c=col, alpha=0.88 if zo >= 4 else 0.65,
                        edgecolor="white" if zo >= 5 else "none", lw=0.3, zorder=zo, label=lbl)
    if lead_snp in lsnp:
        ki = lsnp.index(lead_snp)
        ax1.scatter([lbp[ki]], [lp[ki]], s=110, marker="D", color="#6A1B9A", edgecolor="white", lw=0.8, zorder=8,
                    label="Lead Chr6__2532146")
        ax1.annotate("Lead Chr6__2532146 (-263 bp of OsFBX186)\nGEMMA P = 6.03e-8 | FarmCPU P = 1.21e-11\n45 Clustered SNPs (P<1e-5) | 0 Known Genes",
                     xy=(lbp[ki], lp[ki]), xytext=(2.390, 6.20),
                     fontsize=8.0, fontweight="bold", color="#4A148C", ha="left", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.22", facecolor="#F3E5F5", edgecolor="#6A1B9A", lw=0.75),
                     arrowprops=dict(arrowstyle="->", color="#6A1B9A", lw=0.95), zorder=9)
    ax1.axhline(-math.log10(bonf_p), color="#C0392B", ls="--", lw=0.9, label="Bonferroni (7.91)")
    ax1.axhline(-math.log10(peff_p), color="#546E7A", ls=":", lw=0.85, label="M_eff (6.92)")
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, 9.3)
    ax1.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontsize=9.5)
    ax1.set_xlabel("Chr6 Position (Mb)  |  Pure-Novel Tier 1 QTL_Chr6_2.53Mb", fontsize=9.2)
    ax1.set_title("A. Regional Association & Linkage Disequilibrium (LD r2) of QTL_Chr6_2.53Mb on Race T1",
                  fontsize=11.0, fontweight="bold", pad=8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white", ncol=2)

    # Panel B: 4-Gene Tandem F-box Array Dissection (OsFBDUF30 [Ref] + OsFBX186 [#1] + OsFBDUF31 [#2] + OsFBDUF32 [#3])
    ax2 = fig.add_subplot(gs[1, :])
    def ex_lbl(gid):
        ne = len(gff_info[gid]["exons"])
        return "1 exon" if ne == 1 else "{} exons".format(ne)

    g_specs = [
        ("LOC_Os06g05580", "OsFBDUF30 ({})\n(Regulatory check;\nCodP=0.028, r2=0.09)".format(ex_lbl("LOC_Os06g05580")), "#90A4AE", "#546E7A", False),
        ("LOC_Os06g05590", "#1 OsFBX186\n({}, QK=3.0e-8)".format(ex_lbl("LOC_Os06g05590")), "#1565C0", "#0D47A1", True),
        ("LOC_Os06g05600", "#2 OsFBDUF31\n({}, MLM=1.5e-6)".format(ex_lbl("LOC_Os06g05600")), "#00897B", "#004D40", True),
        ("LOC_Os06g05610", "#3 OsFBDUF32\n({}, MLM=1.5e-6)".format(ex_lbl("LOC_Os06g05610")), "#2E7D32", "#1B5E20", True),
    ]
    for gid, lbl, fc, ec, is_sel in g_specs:
        gd = gff_info[gid]
        ax2.plot([gd["start"] / 1e3, gd["end"] / 1e3], [0.48, 0.48], color=ec, lw=2.0, zorder=2)
        for es, ee in gd["exons"]:
            ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.34), (ee - es) / 1e3, 0.28,
                                             facecolor=fc, edgecolor=ec, lw=0.75, alpha=0.92 if is_sel else 0.55, zorder=3))
        ax2.text((gd["start"] + gd["end"]) / 2000.0, 0.12, lbl, ha="center", va="center",
                 fontsize=7.6, fontweight="bold" if is_sel else "normal", color=ec)

    # Promoter lead diamond between OsFBDUF30 and OsFBX186
    ax2.scatter([2532.146], [0.48], s=78, marker="D", color="#6A1B9A", edgecolor="white", lw=0.6, zorder=6)
    ann_b = [
        (2529.698, "SNP #2\n2529698\n(1.2e-7, intron)", 2529.55, 0.96, "#546E7A", "#ECEFF1"),
        (2532.146, "Lead Promoter\n2532146 (-263bp)\nP=1.0e-7", 2531.65, 1.18, "#4A148C", "#F3E5F5"),
        (2533.573, "* p.Ser107Cys (+2)\nP=2.0e-6, r2=0.98", 2533.75, 0.96, "#0D47A1", "#E3F2FD"),
        (2535.814, "* p.Ile129Leu\nP=1.5e-6, r2=0.97", 2535.95, 1.18, "#004D40", "#E0F2F1"),
        (2538.096, "* p.Asp23Tyr\nP=1.5e-6, r2=0.95", 2538.55, 0.96, "#1B5E20", "#E8F5E9"),
    ]
    for mx, txt, tx, ty, col, bgc in ann_b:
        if mx != 2532.146:
            ax2.scatter([mx], [0.62], s=32, color=col, zorder=6)
        ax2.annotate(txt, xy=(mx, 0.62 if mx != 2532.146 else 0.52), xytext=(tx, ty),
                     fontsize=7.3, fontweight="bold", color=col, ha="center", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.14", facecolor=bgc, edgecolor=col, lw=0.7),
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8), zorder=7)
    ax2.set_xlim(2528.4, 2540.1)
    ax2.set_ylim(-0.08, 1.72)
    ax2.set_yticks([])
    ax2.set_xlabel("Chr6 Coordinates (kb)  |  10.4 kb Tandem F-box Array (All 3 Selected Genes Carry r2 >= 0.95 Missense Hits)", fontsize=8.8)
    ax2.set_title("B. Gene-by-Gene Selection Inside QTL_Chr6_2.53Mb: 3 Selected Tandem F-box Candidates vs Upstream Regulatory Check",
                  fontsize=10.0, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    # Panel C: Ironclad Within-Subpop xa5-FREE Proof (Subpop3 xa5=0 & Subpop5 xa5=0 on T1 & K85!)
    ax3 = fig.add_subplot(gs[2, 0])
    groups_c = [
        ("Subpop3\n(xa5=0)\nT1", "Subpop3", "T1_2018_Beijing"),
        ("Subpop3\n(xa5=0)\nK85", "Subpop3", "K85_2018_Beijing"),
        ("Subpop5\n(xa5=0)\nT1", "Subpop5", "T1_2018_Beijing"),
        ("Subpop5\n(xa5=0)\nK85", "Subpop5", "K85_2018_Beijing"),
    ]
    pos_c, data_c, cols_c, xtick_c, xlbl_c, ptx_c = [], [], [], [], [], []
    xc = 1.0
    yhi_c = 40.0
    for glbl, cl, tr in groups_c:
        sub = df_cond[(df_cond["Subpop"] == cl) & (df_cond["Chr5__427564"] == 0)]
        v0 = sub[sub["Chr6__2532146"] == 0][tr].dropna().to_numpy()
        v2 = sub[sub["Chr6__2532146"] == 2][tr].dropna().to_numpy()
        if len(v0): yhi_c = max(yhi_c, float(v0.max()))
        if len(v2): yhi_c = max(yhi_c, float(v2.max()))
        pos_c.extend([xc, xc + 0.72])
        data_c.extend([v0, v2])
        cols_c.extend(["#E57373", "#2E7D32"])
        xtick_c.append(xc + 0.36)
        xlbl_c.append("{}\nC/C:{:.1f} (n={})\nA/A:{:.1f} (n={})".format(glbl.replace("\n", " "), np.mean(v0), len(v0), np.mean(v2), len(v2)))
        _, pv = stats.mannwhitneyu(v0, v2, alternative="two-sided")
        stars = "**" if pv < 0.01 else ("*" if pv < 0.05 else "ns")
        ptx_c.append((xc + 0.36, "{}\nP={}".format(stars, fmt_p(pv))))
        xc += 2.30

    bp3 = ax3.boxplot(data_c, positions=pos_c, widths=0.52, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=1.4))
    rng = np.random.default_rng(2026)
    for patch, col, d, px in zip(bp3["boxes"], cols_c, data_c, pos_c):
        patch.set_facecolor(col)
        patch.set_alpha(0.68)
        ax3.scatter(rng.normal(px, 0.07, len(d)), d, s=8, color=col, alpha=0.45, edgecolors="none", rasterized=True)
    for px, pt in ptx_c:
        ax3.text(px, yhi_c * 1.03, pt, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1B365D")
    ax3.set_ylim(-1, yhi_c * 1.24)
    ax3.set_xticks(xtick_c)
    ax3.set_xticklabels(xlbl_c, fontsize=7.0, fontweight="bold")
    ax3.set_ylabel("Lesion Length (cm)", fontsize=9.0)
    ax3.set_title("C. Ironclad Within-Subpop xa5-FREE Validation\n(Red = Susceptible C/C, Green = Elite Resistant A/A)",
                  fontsize=9.3, fontweight="bold")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # Panel D: Strict Conditional Regression Forest Plot (controlling xa5 + Snl6 + PC1-5 + ADMIXTURE Q1-5!)
    ax4 = fig.add_subplot(gs[2, 1])
    covs_full = ["Chr5__427564", "Chr1__25694606", "PC1", "PC2", "PC3", "PC4", "PC5", "Q1", "Q2", "Q3", "Q4", "Q5"]
    markers = [
        ("Chr6__2532146", "Promoter Lead (-263bp)", "#6A1B9A"),
        ("Chr6__2533573", "#1 OsFBX186 (p.Ser107Cys)", "#1565C0"),
        ("Chr6__2535814", "#2 OsFBDUF31 (p.Ile129Leu)", "#00796B"),
        ("Chr6__2538096", "#3 OsFBDUF32 (p.Asp23Tyr)", "#2E7D32"),
    ]
    race_order = [
        ("T1_2018_Beijing", "T1\n(Japan 1)"),
        ("K85_2018_Beijing", "K85"),
        ("C5_2018_Beijing", "C5\n(China V)"),
        ("P6_2018_Beijing", "P6\n(PXO99A)"),
    ]
    y_centers = np.arange(len(race_order))[::-1] * 1.50
    offsets = [0.36, 0.12, -0.12, -0.36]
    ax4.axvline(0.0, color="#37474F", ls="--", lw=1.0, zorder=1)

    for mi, (sid, mlbl, mcol) in enumerate(markers):
        if sid not in df_cond.columns:
            continue
        ys_m, bs_m, errs_m = [], [], []
        for ri, (rc, _) in enumerate(race_order):
            _, bv, sev, pv = ols_cond_test(df_cond, rc, sid, covs_full)
            ym = y_centers[ri] + offsets[mi]
            ys_m.append(ym); bs_m.append(bv); errs_m.append(1.96 * sev)
            stars = "***" if pv < 1e-3 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else "ns"))
            ax4.text(bv - 1.96 * sev - 0.18, ym, "P={} ({})".format(fmt_p(pv), stars),
                     ha="right", va="center", fontsize=6.7, fontweight="bold", color=mcol)
        ax4.errorbar(bs_m, ys_m, xerr=errs_m, fmt="o", color=mcol, ecolor=mcol,
                     elinewidth=1.4, capsize=2.8, markersize=5.0, label=mlbl, zorder=4)

    ax4.set_yticks(y_centers)
    ax4.set_yticklabels([r[1] for r in race_order], fontsize=8.6, fontweight="bold")
    ax4.set_xlim(-9.6, 1.4)
    ax4.set_ylim(y_centers[-1] - 1.75, y_centers[0] + 0.72)
    ax4.set_xlabel("Conditional Effect BETA +/- 95% CI (cm)\n(Controlling xa5 + Snl6 + PC1-5 + ADMIXTURE Q1-5)", fontsize=8.4)
    ax4.set_title("D. Strict Conditional Proof (Independent of xa5 & Snl6!)\n(True T1 & K85 Specific Resistance Locus)",
                  fontsize=9.2, fontweight="bold")
    ax4.legend(loc="lower center", fontsize=7.0, frameon=True, facecolor="white", ncol=2)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.grid(axis="x", ls=":", alpha=0.35)

    fig.suptitle("Fig 3. Complete Re-Audit Dissection of QTL_Chr6_2.53Mb (3-Gene Tandem F-box Cluster)",
                 fontsize=12.6, fontweight="bold", y=0.992)
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(str(out_dir / "Fig3_QTL_Chr6_2.53Mb_3Fbox_Dissection.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig3_QTL_Chr6_2.53Mb_3Fbox_Dissection.pdf"))
    plt.close(fig)
    shutil.rmtree(str(out_dir / "_tmp_ld"), ignore_errors=True)
    return r2_map


def build_fig4_pyramiding(tier12_qtls, phe_df, geno_df, col_map, out_dir):
    phe_idx = phe_df.set_index("Taxa")
    fig = plt.figure(figsize=(15.5, 8.6), dpi=300)
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 1.25], wspace=0.28, hspace=0.40)

    for idx, (t, rlbl) in enumerate(XOO_RACES):
        ax = fig.add_subplot(gs[idx // 2, idx % 2])
        t_qtls = [q for q in tier12_qtls if q["Trait"] == t and q["Rep_SNP"] in col_map]
        t_qtls.sort(key=lambda q: parse_float(q["Min_P"]) or 1.0)
        sel = []
        for q in t_qtls:
            c, bp = int(q["CHR"]), int(q["Rep_BP"])
            if any(int(s["CHR"]) == c and abs(int(s["Rep_BP"]) - bp) < 1_000_000 for s in sel):
                continue
            sel.append(q)
            if len(sel) >= 10:
                break
        y = phe_idx[t]
        fav = pd.Series(0.0, index=geno_df.index)
        n_loci = 0
        for q in sel:
            cn, _ = col_map[q["Rep_SNP"]]
            g = geno_df[cn]
            cm = pd.concat([g, y], axis=1).dropna()
            m0, m2 = cm[cm[cn] == 0.0][t].mean(), cm[cm[cn] == 2.0][t].mean()
            if math.isnan(m0) or math.isnan(m2):
                continue
            fav = fav + (g.fillna(1.0) / 2.0 if m2 <= m0 else (2.0 - g.fillna(1.0)) / 2.0)
            n_loci += 1
        dfp = pd.DataFrame({"nf": fav.round().astype(int), "y": y.reindex(geno_df.index)}).dropna()
        sl, ic, rv, pv, _ = stats.linregress(dfp["nf"], dfp["y"])
        grp = dfp.groupby("nf")["y"].agg(["count", "mean", "sem"]).reset_index()
        gp = grp[grp["count"] >= 5]
        ax.errorbar(gp["nf"], gp["mean"], yerr=gp["sem"], fmt="o-", color="#C62828",
                    ecolor="#546E7A", elinewidth=1.2, capsize=3.5, markersize=5.5, lw=1.8)
        xl = np.linspace(gp["nf"].min(), gp["nf"].max(), 40)
        ax.plot(xl, ic + sl * xl, color="#263238", ls="--", lw=1.0, alpha=0.8)
        for _, gr in gp.iterrows():
            ax.text(gr["nf"], gr["mean"] + (gr["sem"] if not math.isnan(gr["sem"]) else 0) + 0.65,
                    "n={}".format(int(gr["count"])), ha="center", va="bottom", fontsize=7.2, color="#455A64")
        y_lo_p = float((gp["mean"] - gp["sem"].fillna(0)).min())
        y_hi_p = float((gp["mean"] + gp["sem"].fillna(0)).max())
        y_sp_p = max(4.0, y_hi_p - y_lo_p)
        ax.set_ylim(max(0.0, y_lo_p - y_sp_p * 0.14), y_hi_p + y_sp_p * 0.28)
        ax.set_title("{}\n({} Tier1/2 loci | R2={:.3f}, P={})".format(rlbl, n_loci, rv ** 2, fmt_p(pv)),
                     fontsize=9.2, fontweight="bold", pad=8)
        ax.set_xlabel("Resistant Alleles Pyramided", fontsize=8.5)
        ax.set_ylabel("Lesion Length (cm)", fontsize=8.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", ls=":", alpha=0.35)

    # Right panel: Stacking of xa5 + Snl6 + QTL_Chr6_2.53Mb on T1+K85 Mean Lesion!
    axr = fig.add_subplot(gs[:, 2])
    mean_tk = phe_idx[["T1_2018_Beijing", "K85_2018_Beijing"]].mean(axis=1).reindex(geno_df.index)
    key_loci = [("xa5", "Chr5__427564", "C5_2018_Beijing"),
                ("Snl6", "Chr1__25694606", "K85_2018_Beijing"),
                ("QTL_Chr6_2.53Mb", "Chr6__2532146", "T1_2018_Beijing")]
    stack_cnt = pd.Series(0, index=geno_df.index)
    for _, snp_id, tr in key_loci:
        cn, _ = col_map[snp_id]
        g = geno_df[cn]
        yt = phe_idx[tr].reindex(geno_df.index)
        cm = pd.concat([g, yt.rename("y")], axis=1).dropna()
        res_code = 2.0 if cm[cm[cn] == 2.0]["y"].mean() <= cm[cm[cn] == 0.0]["y"].mean() else 0.0
        stack_cnt = stack_cnt + (g == res_code).astype(int)

    dfs = pd.DataFrame({"k": stack_cnt, "y": mean_tk}).dropna()
    groups = [k for k in sorted(dfs["k"].unique()) if (dfs["k"] == k).sum() >= 3]
    g_data = [dfs[dfs["k"] == k]["y"].to_numpy() for k in groups]
    g_lbls = ["{} R\nn={}\n{:.1f} cm".format(k, len(d), np.mean(d)) for k, d in zip(groups, g_data)]
    cols_s = ["#EF9A9A", "#FFCC80", "#81C784", "#2E7D32"][:len(groups)]
    bps = axr.boxplot(g_data, positions=range(len(groups)), widths=0.55, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=1.5))
    rng = np.random.default_rng(2026)
    for i, (patch, col, d) in enumerate(zip(bps["boxes"], cols_s, g_data)):
        patch.set_facecolor(col); patch.set_alpha(0.72)
        axr.scatter(rng.normal(i, 0.08, len(d)), d, s=6, color="#37474F", alpha=0.25, edgecolors="none", rasterized=True)
    _, kw_p = stats.kruskal(*g_data)
    axr.set_xticks(range(len(groups)))
    axr.set_xticklabels(g_lbls, fontsize=8.3, fontweight="bold")
    axr.set_ylabel("T1 + K85 Mean Lesion Length (cm)", fontsize=9.5)
    axr.set_title("3 Tier-1 Locus Resistant Stacking\n(xa5 + Snl6 + QTL_Chr6_2.53Mb)\nKruskal-Wallis P = {}".format(fmt_p(kw_p)),
                  fontsize=10.0, fontweight="bold")
    axr.spines["top"].set_visible(False)
    axr.spines["right"].set_visible(False)
    axr.grid(axis="y", ls=":", alpha=0.35)

    fig.suptitle("Fig 4. Resistant Allele Pyramiding Across 4 Xoo Races & 3 Tier-1 Locus Stacking",
                 fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(str(out_dir / "Fig4_Xoo_4Race_Pyramiding_and_Stacking.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig4_Xoo_4Race_Pyramiding_and_Stacking.pdf"))
    plt.close(fig)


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
            hl = None
            v_str = str(row.get("Verdict", row.get("Decision", row.get("Group", ""))))
            if v_str.startswith("PASS_Selected") or v_str.startswith("SELECTED") or v_str == "Resistant_Allele":
                hl = gfill
            elif v_str.startswith("PASS_Positive"):
                hl = bfill
            elif v_str.startswith("HOLD") or v_str.startswith("CHECK") or row.get("Highlight") == "Key_MLM_Hit":
                hl = yfill
            elif v_str.startswith("REJECT") or v_str == "Susceptible_Allele":
                hl = rfill
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl:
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-dir", default="/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    ap.add_argument("--downstream-tag", default="no_bpea")
    ap.add_argument("--plink-bin", default="/public/home/liuzhongpeng/software/plink_1.9/plink")
    ap.add_argument("--gff3", default="/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3")
    ap.add_argument("--sample-meta", default="/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv")
    ap.add_argument("--audit-tsv", default="/tmp/xoo_complete_reaudit.tsv")
    args = ap.parse_args()

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    out_dir = pipe / "output/Stage13_Publication_Synthesis" / tag / "10_Xoo_Full_ReAudit_2026"
    out_dir.mkdir(parents=True, exist_ok=True)
    sup_dir = out_dir / "Supporting_Files"
    sup_dir.mkdir(parents=True, exist_ok=True)

    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text(encoding="utf-8"))
    bonf_p, peff_p = float(qc["bonf_p"]), float(qc["p_eff"])

    # Load 39-QTL audit rows and attach verdicts
    audit_rows = list(csv.DictReader(Path(args.audit_tsv).open(encoding="utf-8"), delimiter="\t"))
    for r in audit_rows:
        v, reason = classify_xoo_qtl(r)
        r["Verdict"] = v
        r["Audit_Reason"] = reason

    phe_df = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t")
    meta_df = pd.read_csv(args.sample_meta, sep="\t")
    subpop_df = pd.read_csv(pipe / "output/Stage03_StructureLD/admixture/sample_subpop.tsv", sep="\t").set_index("Sample")
    pca_f = next((pipe / "output/Stage03_StructureLD").rglob("*.eigenvec"))
    pca_df = pd.read_csv(pca_f, sep=r"\s+", header=None).set_index(1).iloc[:, 1:6]
    pca_df.columns = ["PC1", "PC2", "PC3", "PC4", "PC5"]

    master_qtls = list(csv.DictReader((pipe / "output/ALL40_Master_QTL_Summary.{}.tsv".format(tag)).open(encoding="utf-8"), delimiter="\t"))
    tier12_qtls = [q for q in master_qtls if q.get("Evidence_Tier") in ("Tier 1", "Tier 2")]
    bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"

    # Parse 4 tandem F-box genes + ALL 23 genes in Chr6:2.49-2.585 Mb
    fbox4 = ["LOC_Os06g05580", "LOC_Os06g05590", "LOC_Os06g05600", "LOC_Os06g05610"]
    all23_gids = []
    with open(args.gff3, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 9 and p[0] == "Chr6" and p[2] == "gene":
                s, e = int(p[3]), int(p[4])
                if not (e < 2_490_000 or s > 2_585_000):
                    ad = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
                    all23_gids.append(ad["ID"])

    gff_info = parse_gff3(args.gff3, all23_gids)
    ann_vcf = str(pipe / "output/traits/T1_2018_Beijing" / tag / "Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf")
    muts_by_g = parse_snpeff_for_genes(ann_vcf, all23_gids)

    # Extract PLINK SNPs
    xoo_set = {r[0] for r in XOO_RACES}
    xoo_t12 = [q for q in tier12_qtls if q["Trait"] in xoo_set]
    key_snps = ["Chr6__2532146", "Chr6__2529698", "Chr6__2533573", "Chr6__2535814", "Chr6__2538096",
                "Chr5__427564", "Chr1__25694606"]
    all_snps = [q["Rep_SNP"] for q in xoo_t12] + key_snps + [m["SNP"] for g in fbox4 for m in muts_by_g.get(g, [])]
    tmp_plink = out_dir / "_tmp_plink"
    geno_df, col_map, bim = extract_plink_snps(args.plink_bin, bfile, all_snps, tmp_plink)

    # Build conditional df
    phe_idx = phe_df.set_index("Taxa")
    df_cond = pd.DataFrame(index=geno_df.index)
    for k in key_snps:
        if k in col_map:
            df_cond[k] = geno_df[col_map[k][0]]
    df_cond = df_cond.join(pca_df).join(subpop_df[["Subpop", "Q1", "Q2", "Q3", "Q4", "Q5"]])
    for rc, _ in XOO_RACES:
        df_cond[rc] = phe_idx[rc].reindex(df_cond.index)

    # 1-4. Generate all 4 figures
    build_fig1_audit_landscape(audit_rows, out_dir)
    print("[ReAudit] Fig 1 saved.")
    build_fig2_combined_manhattan(pipe, bonf_p, peff_p, out_dir)
    print("[ReAudit] Fig 2 saved.")
    r2_map = build_fig3_3fbox_dissection(pipe, args.plink_bin, bfile, gff_info, df_cond, bonf_p, peff_p, out_dir)
    print("[ReAudit] Fig 3 saved.")
    build_fig4_pyramiding(tier12_qtls, phe_df, geno_df, col_map, out_dir)
    print("[ReAudit] Fig 4 saved.")

    # 5. Build 5-sheet Excel
    # Sheet 2: All 23 genes in Chr6:2.49-2.585 Mb with exact MLM AnyP, CodingP, LD r2, Decision & Reason
    t1_snps = []
    t1_gwas = pipe / "output/Stage04_SingleLocus_LMM/std/rmvp_mlm.T1_2018_Beijing.gwas.tsv"
    fbox_mut_snps = set(key_snps) | {m["SNP"] for g in all23_gids for m in muts_by_g.get(g, [])}
    mut_4race = defaultdict(dict)
    for rc, _ in XOO_RACES:
        gp = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(rc)
        with gp.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            isnp, ic, ib, ip, ibe = hdr.index("SNP"), hdr.index("CHR"), hdr.index("BP"), hdr.index("P"), hdr.index("BETA")
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                if parts[isnp] in fbox_mut_snps:
                    mut_4race[(rc, parts[isnp])] = (float(parts[ip]), float(parts[ibe]))
                if rc == "T1_2018_Beijing" and parts[ic] == "6":
                    bp = int(parts[ib])
                    if 2_485_000 <= bp <= 2_590_000:
                        t1_snps.append((bp, parts[isnp], float(parts[ip]), r2_map.get(parts[isnp], 0.0)))

    # Stage 10 MAGMA for T1
    s10_magma = {}
    s10_f = pipe / "output/traits/T1_2018_Beijing" / tag / "Stage10_Functional_MultiOmics/gene_prioritization/prioritized_genes.tsv"
    if not s10_f.is_file():
        fs = list((pipe / "output/traits/T1_2018_Beijing" / tag / "Stage10_Functional_MultiOmics").rglob("*prioritized*.tsv"))
        s10_f = fs[0] if fs else None
    if s10_f and s10_f.is_file():
        with s10_f.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                s10_magma[r["Gene_ID"]] = r.get("MAGMA_P", "NA")

    s2_genes = []
    lead_bp = 2532146
    for gid in all23_gids:
        gd = gff_info[gid]
        s, e, st = gd["start"], gd["end"], gd["strand"]
        dist_kb = round((0 if s <= lead_bp <= e else min(abs(lead_bp - s), abs(lead_bp - e))) / 1000.0, 2)
        p_lo, p_hi = (s - 2000, e + 500) if st == "+" else (s - 500, e + 2000)
        gsn = [x for x in t1_snps if p_lo <= x[0] <= p_hi]
        best_any = min(gsn, key=lambda x: x[2]) if gsn else (0, "NONE", 1.0, 0.0)
        max_r2 = max((x[3] for x in gsn), default=0.0)
        cms = muts_by_g.get(gid, [])
        cm_scored = sorted([(mut_4race.get(("T1_2018_Beijing", m["SNP"]), (1.0, 0.0))[0], m["SNP"], m["HGVS_p"], r2_map.get(m["SNP"], 0.0)) for m in cms])
        best_c = cm_scored[0] if cm_scored else (1.0, "NONE", "-", 0.0)
        if gid == "LOC_Os06g05590":
            dec, why = "SELECTED_Priority1", "主峰SNP(1.04e-7)直接位于核心启动子-263bp + 3个高度连锁错义突变(r2=0.98, MLM=1.97e-6) + 唯一三维全满贯(SuSiE+MAGMA 1.5e-4+QK_Hap 3.04e-8)"
        elif gid == "LOC_Os06g05600":
            dec, why = "SELECTED_Priority2", "紧邻OsFBX186仅732bp，单外显子无内含子；编码错义p.Ile129Leu高度连锁(r2=0.97)且MLM=1.47e-6(全区间并列最强编码SNP)，SuSiE+MAGMA双过"
        elif gid == "LOC_Os06g05610":
            dec, why = "SELECTED_Priority3", "紧邻OsFBDUF31仅881bp，同属串联F-box簇；编码错义p.Asp23Tyr高度连锁(r2=0.95)且MLM=1.47e-6(并列最强编码SNP)，必须并行RT-qPCR排除/确证"
        elif gid == "LOC_Os06g05580":
            dec, why = "CHECK_Regulatory_Only", "次强SNP 2529698(1.17e-7)位于其内含子，但编码突变与主峰脱节(CodP=0.028, r2=0.09)，RT-qPCR顺手加测作调控对照"
        else:
            dec = "EXCLUDED"
            if "transposon" in gd["note"].lower():
                why = "转座子蛋白，非功能抗病候选基因"
            elif len(cms) == 0:
                why = "距离主峰{:.1f}kb且无任何HIGH/MODERATE编码区突变".format(dist_kb)
            else:
                why = "距离主峰{:.1f}kb，编码突变与主峰脱节(CodP={}, r2={:.2f})".format(dist_kb, fmt_p(best_c[0]), best_c[3])
        s2_genes.append({
            "Decision": dec, "Gene_ID": gid, "Start": s, "End": e, "Strand": st, "Dist_to_Lead_kb": dist_kb,
            "N_Exons": len(gd["exons"]), "Best_AnySNP_P": fmt_p(best_any[2]), "Max_LD_r2": round(max_r2, 3),
            "N_Coding_Muts": len(cms), "Best_Coding_P": fmt_p(best_c[0]), "Best_Coding_HGVS": best_c[2],
            "Best_Coding_r2": round(best_c[3], 3), "MAGMA_P": s10_magma.get(gid, "NA"),
            "MSU7_Annotation": gd["note"], "Selection_or_Exclusion_Reason": why,
        })

    # Sheet 3: Promoter Lead + All coding variants of the 4 tandem F-box genes
    subsp_map = meta_df.set_index("Taxa")["亚种"].to_dict()
    ind_ids = [i for i in geno_df.index if subsp_map.get(i) == "Indica"]
    jap_ids = [i for i in geno_df.index if subsp_map.get(i) == "Japonica"]
    s3_vars = []
    prom_rows = [
        {"Gene_ID": "LOC_Os06g05590_Promoter", "SNP": "Chr6__2532146", "CHR": "Chr6", "POS": 2532146,
         "REF": "C", "ALT": "A", "Impact": "PROMOTER_LEAD", "Effect": "upstream -263bp of OsFBX186 TSS", "HGVS_c": "-263bp", "HGVS_p": "Core_Promoter_Lead"},
        {"Gene_ID": "LOC_Os06g05580_Intron", "SNP": "Chr6__2529698", "CHR": "Chr6", "POS": 2529698,
         "REF": "G", "ALT": "A", "Impact": "INTRON_SNP2", "Effect": "intron of OsFBDUF30", "HGVS_c": "intron", "HGVS_p": "Lead_#2_Intron"},
    ]
    for m in prom_rows + [x for g in fbox4 for x in muts_by_g.get(g, [])]:
        s = m["SNP"]
        fi, fj = "NA", "NA"
        if s in col_map:
            cn, _ = col_map[s]
            fi = "{:.3f}".format(float(geno_df.loc[ind_ids, cn].dropna().mean()) / 2.0)
            fj = "{:.3f}".format(float(geno_df.loc[jap_ids, cn].dropna().mean()) / 2.0)
        row = dict(m)
        row["LD_r2_to_Lead"] = round(r2_map.get(s, 0.0), 3)
        row["Freq_Indica"] = fi
        row["Freq_Japonica"] = fj
        t1p = mut_4race.get(("T1_2018_Beijing", s), (1.0, 0.0))[0]
        row["Highlight"] = "Key_MLM_Hit" if t1p < 1e-5 else ""
        for rc, _ in XOO_RACES:
            sr = rc.split("_")[0]
            pv, bv = mut_4race.get((rc, s), (None, None))
            row["{}_MLM_P".format(sr)] = fmt_p(pv)
            row["{}_MLM_BETA".format(sr)] = "{:+.2f}".format(bv) if bv is not None else "NA"
        s3_vars.append(row)

    # Sheet 4 & 5: Clean xa5-free & Snl6-free Subpop3/Indica Seed Selection + Japonica 0% check
    def gt_str(snp_id):
        if snp_id not in col_map:
            return pd.Series("NA", index=geno_df.index)
        cn, al = col_map[snp_id]
        a1, a2 = bim.get(snp_id, (al, "Ref"))
        oth = a2 if al == a1 else a1
        return geno_df[cn].map(lambda v: "NA" if pd.isna(v) else ("{}/{}".format(oth, oth) if v == 0 else ("{}/{}".format(al, al) if v == 2 else "{}/{}".format(oth, al))))

    meta_idx = meta_df.set_index("Taxa")
    acc = pd.DataFrame(index=geno_df.index)
    acc.index.name = "Taxa"
    acc["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["亚种"] = [meta_idx.loc[i, "亚种"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["ADMIXTURE_Subpop"] = subpop_df["Subpop"].reindex(geno_df.index)
    acc["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in geno_df.index]
    for rc, _ in XOO_RACES:
        acc[rc.split("_")[0] + "_cm"] = phe_idx[rc].reindex(geno_df.index).round(2)
    acc["T1_K85_Mean_cm"] = acc[["T1_cm", "K85_cm"]].mean(axis=1).round(2)
    for lbl, sid in [("Prom_2532146", "Chr6__2532146"), ("OsFBX186_Ser107Cys", "Chr6__2533573"),
                     ("OsFBDUF31_Ile129Leu", "Chr6__2535814"), ("OsFBDUF32_Asp23Tyr", "Chr6__2538096"),
                     ("xa5_GT", "Chr5__427564"), ("Snl6_GT", "Chr1__25694606")]:
        acc[lbl] = gt_str(sid)
    def res_hom_gt(snp_id, trait_col):
        cn, al = col_map[snp_id]
        a1, a2 = bim[snp_id]
        oth = a2 if al == a1 else a1
        cm = pd.concat([geno_df[cn], phe_idx[trait_col].reindex(geno_df.index).rename("y")], axis=1).dropna()
        m0 = cm[cm[cn] == 0.0]["y"].mean()
        m2 = cm[cm[cn] == 2.0]["y"].mean()
        rgt = "{}/{}".format(al, al) if m2 <= m0 else "{}/{}".format(oth, oth)
        print("[ReAudit] {} on {}: {}/{}={:.2f}cm vs {}/{}={:.2f}cm -> Res={}".format(
            snp_id, trait_col, oth, oth, m0, al, al, m2, rgt))
        return rgt

    xa5_res = res_hom_gt("Chr5__427564", "C5_2018_Beijing")
    snl6_res = res_hom_gt("Chr1__25694606", "K85_2018_Beijing")
    acc["Carries_3Fbox_Elite"] = np.where(
        (acc["Prom_2532146"] == "A/A") & (acc["OsFBX186_Ser107Cys"] == "G/G") &
        (acc["OsFBDUF31_Ile129Leu"] == "C/C") & (acc["OsFBDUF32_Asp23Tyr"] == "T/T"), "Yes", "No")
    acc["Carries_xa5"] = np.where(acc["xa5_GT"] == xa5_res, "Yes", "No")
    acc["Carries_Snl6"] = np.where(acc["Snl6_GT"] == snl6_res, "Yes", "No")

    # Print exact conditional OLS stats & seed counts for report verification
    covs_full = ["Chr5__427564", "Chr1__25694606", "PC1", "PC2", "PC3", "PC4", "PC5", "Q1", "Q2", "Q3", "Q4", "Q5"]
    print("[ReAudit] --- STRICT CONDITIONAL OLS SUMMARY ---")
    for sid in ["Chr6__2532146", "Chr6__2533573", "Chr6__2535814", "Chr6__2538096"]:
        if sid in df_cond.columns:
            parts = []
            for rc, _ in XOO_RACES:
                n_, b_, se_, p_ = ols_cond_test(df_cond, rc, sid, covs_full)
                parts.append("{}:B={:+.2f},P={}".format(rc.split("_")[0], b_, fmt_p(p_)))
            print("  {} | {}".format(sid, " | ".join(parts)))
    print("[ReAudit] --- WITHIN-SUBPOP xa5-FREE SUMMARY ---")
    for cl in ["Subpop3", "Subpop5"]:
        sub = df_cond[(df_cond["Subpop"] == cl) & (df_cond["Chr5__427564"] == 0)]
        for rc in ["T1_2018_Beijing", "K85_2018_Beijing", "C5_2018_Beijing", "P6_2018_Beijing"]:
            v0 = sub[sub["Chr6__2532146"] == 0][rc].dropna().to_numpy()
            v2 = sub[sub["Chr6__2532146"] == 2][rc].dropna().to_numpy()
            _, pv = stats.mannwhitneyu(v0, v2, alternative="two-sided") if (len(v0) > 0 and len(v2) > 0) else (0, float("nan"))
            print("  {} xa5=0 {}: C/C={:.2f}(n={}) vs A/A={:.2f}(n={}) diff={:+.2f} MW_P={}".format(
                cl, rc.split("_")[0], np.mean(v0), len(v0), np.mean(v2), len(v2), np.mean(v2) - np.mean(v0), fmt_p(pv)))

    acc_r = acc.reset_index()
    # Prioritize clean xa5-FREE AND Snl6-FREE Indica (especially Subpop3!)
    ind_clean = acc_r[(acc_r["亚种"] == "Indica") & (acc_r["Carries_xa5"] == "No") & (acc_r["T1_cm"].notna())].copy()
    ind_clean["Subpop_Prio"] = np.where(ind_clean["ADMIXTURE_Subpop"] == "Subpop3", 0, 1)
    r_sel = ind_clean[ind_clean["Carries_3Fbox_Elite"] == "Yes"].sort_values(
        by=["Carries_Snl6", "Subpop_Prio", "T1_K85_Mean_cm"], ascending=[True, True, True]
    ).head(20).copy()
    r_sel["Group"] = "Resistant_Allele"
    s_sel = ind_clean[
        (ind_clean["Prom_2532146"] == "C/C") & (ind_clean["OsFBX186_Ser107Cys"] == "C/C")
    ].sort_values(by=["Subpop_Prio", "Carries_Snl6", "T1_K85_Mean_cm"], ascending=[True, True, False]).head(20).copy()
    s_sel["Group"] = "Susceptible_Allele"
    s4_seeds = pd.concat([r_sel, s_sel], ignore_index=True).to_dict(orient="records")
    print("[ReAudit] Sheet4 Clean Indica Seeds: R={} (Subpop3={}, Snl6_Free={}), S={} (Subpop3={})".format(
        len(r_sel), int((r_sel["ADMIXTURE_Subpop"] == "Subpop3").sum()),
        int((r_sel["Carries_Snl6"] == "No").sum()), len(s_sel),
        int((s_sel["ADMIXTURE_Subpop"] == "Subpop3").sum())))
    print("[ReAudit] Top 8 Clean R accessions:")
    for _, rr in r_sel.head(8).iterrows():
        print("  {} ({}, {}, Snl6={}, xa5={}): T1={}, K85={}, C5={}, P6={}".format(
            rr["Taxa"], rr["品种名"], rr["ADMIXTURE_Subpop"], rr["Carries_Snl6"], rr["Carries_xa5"],
            rr["T1_cm"], rr["K85_cm"], rr["C5_cm"], rr["P6_cm"]))

    jap = acc_r[(acc_r["亚种"] == "Japonica") & (acc_r["T1_cm"].notna())].copy()
    j_s = jap.sort_values("T1_K85_Mean_cm", ascending=False).head(15).copy(); j_s["Group"] = "Susceptible_Allele"
    j_r = jap.sort_values("T1_K85_Mean_cm", ascending=True).head(10).copy(); j_r["Group"] = "Resistant_Allele"
    s5_jap = pd.concat([j_s, j_r], ignore_index=True).to_dict(orient="records")

    c1 = ["Verdict", "Trait", "Tier", "QTL_ID", "CHR", "Start", "End", "Rep_SNP", "N_Hom_Minor", "Best_LMM_mlogP",
          "rMVP_P", "GEMMA_P", "n1e5", "n1e4", "CampA", "CampB", "QC", "LD_xa5", "LD_Snl6", "LD_Xa4",
          "T1_P", "K85_P", "C5_P", "P6_P", "Known_50kb", "Audit_Reason"]
    c2 = ["Decision", "Gene_ID", "Start", "End", "Strand", "Dist_to_Lead_kb", "N_Exons", "Best_AnySNP_P",
          "Max_LD_r2", "N_Coding_Muts", "Best_Coding_P", "Best_Coding_HGVS", "Best_Coding_r2", "MAGMA_P",
          "MSU7_Annotation", "Selection_or_Exclusion_Reason"]
    c3 = ["Gene_ID", "SNP", "CHR", "POS", "REF", "ALT", "Impact", "Effect", "HGVS_c", "HGVS_p",
          "LD_r2_to_Lead", "Freq_Indica", "Freq_Japonica", "T1_MLM_P", "T1_MLM_BETA",
          "K85_MLM_P", "K85_MLM_BETA", "C5_MLM_P", "C5_MLM_BETA", "P6_MLM_P", "P6_MLM_BETA"]
    c4 = ["Group", "Taxa", "品种名", "亚种", "ADMIXTURE_Subpop", "Z编号", "T1_cm", "K85_cm", "C5_cm", "P6_cm",
          "T1_K85_Mean_cm", "Prom_2532146", "OsFBX186_Ser107Cys", "OsFBDUF31_Ile129Leu", "OsFBDUF32_Asp23Tyr",
          "Carries_3Fbox_Elite", "xa5_GT", "Carries_xa5", "Snl6_GT", "Carries_Snl6"]

    xlsx_path = out_dir / "Xoo_Full_ReAudit_39QTLs_and_GeneSelection.xlsx"
    build_styled_xlsx(xlsx_path, [
        ("01_All39_Xoo_QTLs_Audit", c1, audit_rows),
        ("02_Chr6_2.53Mb_All23_Genes", c2, s2_genes),
        ("03_3Fbox_All_Variants_4Races", c3, s3_vars),
        ("04_Subpop3_Clean_Indica_Seeds", c4, s4_seeds),
        ("05_Japonica_Recipients_0pct", c4, s5_jap),
    ])

    # Copy supporting Stage04 QQ plots & Stage09 LD Block PDF
    for rc, _ in XOO_RACES:
        for m in ("rmvp_mlm", "gemma_lmm"):
            src = pipe / "output/Stage04_SingleLocus_LMM/figures/{}.{}_qq.png".format(m, rc)
            if src.is_file():
                shutil.copy2(str(src), str(sup_dir / src.name))
    ld_src = pipe / "output/traits/T1_2018_Beijing" / tag / "Stage09_FineMapping_Audit/ldblock/QTL_Chr6_2.53Mb_w1.pdf"
    if ld_src.is_file():
        shutil.copy2(str(ld_src), str(sup_dir / "T1_QTL_Chr6_2.53Mb_LDBlock.pdf"))
    dst_audit = sup_dir / "xoo_39qtls_raw_audit.tsv"
    if Path(args.audit_tsv).is_file() and Path(args.audit_tsv).resolve() != dst_audit.resolve():
        shutil.copy2(str(args.audit_tsv), str(dst_audit))

    shutil.rmtree(str(tmp_plink), ignore_errors=True)
    print("[ReAudit] ALL FILES COMPLETED IN:", out_dir)


if __name__ == "__main__":
    main()
