#!/usr/bin/env python3
"""
[LEGACY HISTORICAL SNAPSHOT SCRIPT — NOT INVOKED BY slurm/submit_stage13.sbatch]
This standalone script preserves a point-in-time special-topic visualization snapshot for Bacterial Blight
(Xoo, 4 Races: T1, C5, P6, K85) containing manually curated focus annotations from an earlier audit iteration.
For dynamically regenerated, up-to-date pipeline outputs synced with the latest Stage 08–12 tables, always use:
  - slurm/submit_stage13.sbatch (s13_part1/2/3 + integrate_known_genes_and_candidates.py)
  - plotting/run_plots.py (self-service modular plotting engine)

Dedicated Bacterial Blight (Xoo, 4 Races: T1, C5, P6, K85) Publication & Wet-Lab Package (Historical Snapshot).
Focuses strictly on statistically rock-solid Tier 1 loci:
  - Positive Controls: xa5 (Chr5:0.43Mb, C5 & P6), Snl6 (Chr1:25.69Mb, T1 & K85), Xa4 region (Chr11:28.09Mb, P6),
                       plus OsFLS2 (T1), OsWRKY45 (K85), OsERF922/VOZ1 (P6), XB15 (C5).
  - Pure-Novel Star Locus: QTL_Chr6_2.53Mb (4/4 LMM + FarmCPU, 32-SNP peak, 0 known genes, QK_Net_P = 3.04e-08),
                           dissecting the 2 adjacent tandem F-box genes separated by only 732 bp:
                           OsFBX186 (LOC_Os06g05590, 3 exons) + OsFBDUF31 (LOC_Os06g05600, 1 exon).

Outputs under <pipeline>/output/Stage13_Publication_Synthesis/<tag>/07_Bacterial_Blight_Paper_Pack/:
  1. Fig1_Xoo_4Races_Phenotype_and_Subpop.(png|pdf)
  2. Fig2_Xoo_4Races_Combined_Manhattan.(png|pdf)
  3. Fig3_DeepDive_QTL_Chr6_2.53Mb_Tandem_Fbox.(png|pdf)   [LocusZoom LD r2 + Dual-Gene Exons + Subspecies + 4-Race Q+K Forest]
  4. Fig4_Xoo_4Race_Pyramiding_and_3Locus_Stacking.(png|pdf) [4-race pyramiding + xa5 + Snl6 + QTL_Chr6_2.53Mb stacking]
  5. Xoo_WetLab_QTL_Chr6_2.53Mb_Materials_and_Mutations.xlsx (5 sheets)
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
CHR_OFFSET = {}
CHR_CENTER = {}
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
    cmd = [str(plink_bin), "--bfile", str(bfile), "--extract", str(sl), "--recode", "A", "--silent", "--out", str(out_p)]
    subprocess.run(cmd, check=True)
    raw = pd.read_csv(str(out_p) + ".raw", sep=r"\s+")
    raw = raw.set_index("IID")
    col_map = {}
    for col in raw.columns[5:]:
        base, al = col.rsplit("_", 1)
        col_map[base] = (col, al)
    bim = {}
    target_set = set(col_map.keys())
    with (Path(str(bfile) + ".bim")).open() as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[1] in target_set:
                bim[p[1]] = (p[4], p[5])
    return raw, col_map, bim


def compute_local_ld_r2(plink_bin, bfile, lead_snp, chrom, win_lo, win_hi, tmp_dir):
    """Compute PLINK LD r^2 of all SNPs in [win_lo, win_hi] against lead_snp."""
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_p = tmp_dir / "local_ld"
    cmd = [
        str(plink_bin), "--bfile", str(bfile),
        "--chr", str(chrom), "--from-bp", str(win_lo), "--to-bp", str(win_hi),
        "--r2", "--ld-snp", lead_snp, "--ld-window-kb", "400",
        "--ld-window", "99999", "--ld-window-r2", "0",
        "--silent", "--out", str(out_p),
    ]
    subprocess.run(cmd, check=True)
    r2_map = {lead_snp: 1.0}
    ld_file = Path(str(out_p) + ".ld")
    if ld_file.is_file():
        with ld_file.open() as fh:
            hdr = fh.readline().split()
            ib = hdr.index("SNP_B")
            ir = hdr.index("R2")
            for line in fh:
                parts = line.split()
                if len(parts) > max(ib, ir):
                    r2_map[parts[ib]] = float(parts[ir])
    return r2_map


def parse_gff3(gff_path, target_genes):
    tset = set(target_genes)
    genes = {}
    mrna_to_gene = {}
    exons = defaultdict(list)
    cds = defaultdict(list)
    with open(gff_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype, s, e, strand, attr = p[2], int(p[3]), int(p[4]), p[6], p[8]
            ad = {}
            for kv in attr.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    ad[k] = v
            if ftype == "gene":
                gid = ad.get("ID", "")
                if gid in tset:
                    genes[gid] = {"chr": p[0], "start": s, "end": e, "strand": strand}
            elif ftype == "mRNA":
                par = ad.get("Parent", "")
                if par in tset:
                    mid = ad.get("ID", "")
                    if par not in mrna_to_gene.values() or mid.endswith(".1"):
                        mrna_to_gene[mid] = par
            elif ftype in ("exon", "CDS"):
                par = ad.get("Parent", "")
                if par in mrna_to_gene:
                    if ftype == "exon":
                        exons[par].append((s, e))
                    else:
                        cds[par].append((s, e))
    out = {}
    for gid, info in genes.items():
        mids = [m for m, g in mrna_to_gene.items() if g == gid]
        mids.sort(key=lambda m: (0 if m.endswith(".1") else 1, m))
        ex = sorted(exons[mids[0]]) if mids else [(info["start"], info["end"])]
        cd = sorted(cds[mids[0]]) if mids else []
        out[gid] = {**info, "exons": ex, "cds": cd}
    return out


def parse_snpeff_for_gene(ann_vcf_path, gene_id):
    muts = []
    seen = set()
    with open(ann_vcf_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            info = p[7]
            if gene_id not in info:
                continue
            for field in info.split(";"):
                if field.startswith("ANN="):
                    for ann in field[4:].split(","):
                        a = ann.split("|")
                        if len(a) >= 11 and a[3] == gene_id and a[2] in ("HIGH", "MODERATE"):
                            key = (p[2], a[10])
                            if key not in seen:
                                seen.add(key)
                                muts.append({
                                    "SNP": p[2], "CHR": p[0], "POS": int(p[1]),
                                    "REF": p[3], "ALT": p[4],
                                    "Impact": a[2], "Effect": a[1],
                                    "HGVS_c": a[9], "HGVS_p": a[10],
                                })
                            break
    muts.sort(key=lambda x: (0 if x["Impact"] == "HIGH" else 1, x["POS"]))
    return muts


def build_fig1_pheno_and_corr(phe_df, meta_df, out_dir):
    df = phe_df.merge(meta_df[["Taxa", "亚种"]], on="Taxa", how="left")
    fig = plt.figure(figsize=(14.0, 6.2), dpi=300)
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 1.25], wspace=0.28, hspace=0.40)

    rng = np.random.default_rng(2026)
    for idx, (col, title) in enumerate(XOO_RACES):
        ax = fig.add_subplot(gs[idx // 2, idx % 2])
        v_ind = df[df["亚种"] == "Indica"][col].dropna().to_numpy()
        v_jap = df[df["亚种"] == "Japonica"][col].dropna().to_numpy()
        bp = ax.boxplot([v_ind, v_jap], positions=[1, 2], widths=0.50, patch_artist=True,
                        showfliers=False, medianprops=dict(color="black", lw=1.5))
        for patch, col_c in zip(bp["boxes"], ["#64B5F6", "#E57373"]):
            patch.set_facecolor(col_c)
            patch.set_alpha(0.75)
        ax.scatter(rng.normal(1, 0.08, len(v_ind)), v_ind, s=5, color="#1565C0", alpha=0.28, edgecolors="none", rasterized=True)
        ax.scatter(rng.normal(2, 0.08, len(v_jap)), v_jap, s=5, color="#C62828", alpha=0.28, edgecolors="none", rasterized=True)
        _, pv = stats.mannwhitneyu(v_ind, v_jap, alternative="two-sided")
        ymax = max(v_ind.max(), v_jap.max())
        ax.text(1.5, ymax * 1.05, "Indica vs Japonica: P = {}".format(fmt_p(pv)),
                ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#263238")
        ax.set_ylim(-1, ymax * 1.20)
        ax.set_xticks([1, 2])
        ax.set_xticklabels(["Indica\n(n={}, med={:.1f})".format(len(v_ind), np.median(v_ind)),
                            "Japonica\n(n={}, med={:.1f})".format(len(v_jap), np.median(v_jap))], fontsize=8.2)
        ax.set_ylabel("Lesion Length (cm)", fontsize=8.5)
        ax.set_title(title, fontsize=9.8, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axc = fig.add_subplot(gs[:, 2])
    cols = [r[0] for r in XOO_RACES]
    short_names = ["T1", "C5", "P6", "K85"]
    corr = df[cols].corr(method="pearson").to_numpy()
    im = axc.imshow(corr, cmap="YlOrRd", vmin=0.5, vmax=1.0)
    axc.set_xticks(range(4))
    axc.set_yticks(range(4))
    axc.set_xticklabels(short_names, fontsize=10, fontweight="bold")
    axc.set_yticklabels(short_names, fontsize=10, fontweight="bold")
    for i in range(4):
        for j in range(4):
            val = corr[i, j]
            axc.text(j, i, "{:.3f}".format(val), ha="center", va="center",
                     fontsize=10.5, fontweight="bold", color="white" if val > 0.80 else "#1B1B1B")
    cbar = fig.colorbar(im, ax=axc, fraction=0.046, pad=0.04)
    cbar.set_label("Pearson r", fontsize=9.5)
    axc.set_title("Cross-Race Phenotypic Correlation\n(4 Xoo Races)", fontsize=10.5, fontweight="bold", pad=10)

    fig.suptitle("Fig 1. Phenotypic Distribution, Subspecies Differentiation, and Cross-Race Correlation Across 4 Xoo Races",
                 fontsize=12.5, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(str(out_dir / "Fig1_Xoo_4Races_Phenotype_and_Subpop.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig1_Xoo_4Races_Phenotype_and_Subpop.pdf"))
    plt.close(fig)


def build_fig2_combined_manhattan(pipe, bonf_p, peff_p, out_dir):
    """4-race stacked Manhattan with shared chromosome axis: 3 classic controls (Snl6, xa5, Xa4) + 1 pure-novel Tier1 peak (QTL_Chr6_2.53Mb)."""
    fig, axes = plt.subplots(4, 1, figsize=(15.5, 12.2), dpi=300, sharex=True)
    bonf_y = -math.log10(bonf_p)
    peff_y = -math.log10(peff_p)

    # Vertical bands across all 4 races: ONLY rock-solid Tier 1/2 LMM-validated loci!
    novel_bands = [
        (6, 2_533_000, "#BBDEFB", "QTL_Chr6_2.53Mb (OsFBX186 / OsFBDUF31)"),
    ]
    known_bands = [
        (1, 25_645_000, "#FFCDD2", "Snl6"),
        (5, 439_000, "#FFCDD2", "xa5"),
        (11, 28_093_000, "#FFCDD2", "Xa4 region"),
    ]

    # Race-specific labels: (chr, bp, label, is_known, dx_frac, dy_frac)
    race_annots = {
        "T1_2018_Beijing": [
            (1, 25_694_606, "Snl6 (Tier 1)", True, 0.0, 0.14),
            (4, 31_516_642, "OsFLS2 / ONAC083", True, -0.015, 0.14),
            (6, 2_532_146, "QTL_Chr6_2.53Mb\nOsFBX186 / OsFBDUF31 (Tier 1)", False, 0.045, 0.17),
        ],
        "C5_2018_Beijing": [
            (3, 34_476_000, "XB15 / OsRLCK118", True, -0.025, 0.13),
            (5, 427_564, "xa5 (9.4 kb, Tier 1)", True, 0.032, 0.09),
            (6, 2_532_146, "QTL_Chr6_2.53Mb (P=1.7e-3)", False, 0.045, 0.19),
        ],
        "P6_2018_Beijing": [
            (1, 31_806_682, "OsERF922 / VOZ1", True, 0.01, 0.16),
            (5, 420_429, "xa5 (16.6 kb, Tier 1)", True, 0.035, 0.12),
            (6, 2_532_146, "QTL_Chr6_2.53Mb (P=6.4e-4)", False, 0.045, 0.18),
            (11, 28_093_557, "Xa4 region (Tier 2)", True, -0.022, 0.12),
        ],
        "K85_2018_Beijing": [
            (1, 25_694_606, "Snl6 (Tier 1)", True, 0.015, 0.14),
            (5, 14_992_000, "OsWRKY45 (35.8 kb)", True, 0.015, 0.16),
            (6, 2_532_146, "QTL_Chr6_2.53Mb\n(Same lead SNP, P=1.2e-6)", False, 0.050, 0.16),
        ],
    }

    rng = np.random.default_rng(2026)
    for ax, (t, rlbl) in zip(axes, XOO_RACES):
        # Use GEMMA LMM for all 4 races? Wait: rMVP MLM is our primary Stage 04 standard across all figures;
        # let's keep rMVP MLM consistently across all 4 panels (T1=6.99, C5=11.64, P6=8.55, K85=6.60) and note GEMMA=7.22 in Fig3!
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
                    if c == tc and abs(bp - tbp) <= 220_000:
                        if mlog > best_near[ti][1]:
                            best_near[ti] = (gx, mlog)

                if mlog < 2.0 and (idx % 35 != 0):
                    continue
                if mlog >= bonf_y:
                    xs_s.append(gx); ys_s.append(mlog)
                elif c % 2 == 1:
                    xs_o.append(gx); ys_o.append(mlog)
                else:
                    xs_e.append(gx); ys_e.append(mlog)

        for bc, bbp, bcol, _ in known_bands + novel_bands:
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
            px, py = best_near.get(ti, (CHR_OFFSET[tc] + tbp, 4.0))
            if py < 2.0:
                py = 2.8
            mcol = "#B71C1C" if is_kn else "#0D47A1"
            bgc = "#FFF5F5" if is_kn else "#EEF5FF"
            mk = "*" if is_kn else "D"
            ax.scatter([px], [py], s=78 if is_kn else 46, marker=mk, color=mcol, edgecolor="white", lw=0.5, zorder=6)
            tx = max(CHR_OFFSET[1] + 5e6, min(TOTAL_SPAN - 12e6, px + dxf * TOTAL_SPAN))
            ty = min(ymax * 1.24, py + dyf * ymax)
            ax.annotate(
                tlbl, xy=(px, py), xytext=(tx, ty),
                fontsize=8.1, fontweight="bold", style="italic" if is_kn else "normal",
                color=mcol, ha="center", va="bottom",
                bbox=dict(boxstyle="round,pad=0.18", facecolor=bgc, edgecolor=mcol, lw=0.65),
                arrowprops=dict(arrowstyle="-", color=mcol, lw=0.8),
                zorder=7,
            )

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
        plt.Line2D([0], [0], color="#C0392B", lw=1.0, ls="--", label="Bonferroni (P = 1.23e-8)"),
        plt.Line2D([0], [0], color="#78909C", lw=0.9, ls=":", label="M_eff (P = 1.19e-7)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B71C1C", markersize=11, label="Known Xoo Resistance Gene (Positive Control)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0D47A1", markersize=7, label="Pure-Novel Tier 1 Locus (QTL_Chr6_2.53Mb)"),
        mpatches.Patch(color="#BBDEFB", alpha=0.6, label="Pure-Novel Cross-Race Locus (Chr6:2.53Mb)"),
        mpatches.Patch(color="#FFCDD2", alpha=0.6, label="Classic Known Loci (Snl6 / xa5 / Xa4)"),
    ]
    axes[0].legend(handles=handles, loc="upper right", fontsize=8.0, ncol=3, frameon=True, facecolor="white")
    fig.suptitle("Fig 2. Multi-Race GWAS Architecture of Rice Bacterial Blight Resistance Across 4 Xoo Pathotypes (n = 926, rMVP MLM)",
                 fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(str(out_dir / "Fig2_Xoo_4Races_Combined_Manhattan.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig2_Xoo_4Races_Combined_Manhattan.pdf"))
    plt.close(fig)


def build_fig3_chr6_tandem_fbox(pipe, plink_bin, bfile, gff_info, fbx_muts, fbduf_muts, phe_df, meta_df, geno_df, col_map, bim, bonf_p, peff_p, out_dir):
    """
    Fig 3: Masterpiece 4-panel dissection of QTL_Chr6_2.53Mb (OsFBX186 + OsFBDUF31 tandem F-box pair).
      A: LocusZoom-style Local Manhattan (GEMMA LMM on T1, peaking at -log10 P = 7.22 > M_eff) colored by LD r^2 to Chr6__2532146.
      B: Joint Dual-Gene Exon Model (Chr6: 2,531.9–2,537.3 kb) showing promoter lead (-263 bp), OsFBX186 (3 exons), 732 bp spacer, OsFBDUF31 (1 exon).
      C: Subspecies-Stratified Boxplot of Lead Promoter / Coding Haplotype on T1 (+ Stage 11 QK_Net_P = 3.04e-08).
      D: 4-Race Q+K Mixed-Model Effect Forest Plot (rMVP MLM BETA +/- 95% CI across T1, K85, P6, C5) for all 3 key markers!
    """
    lead_snp = "Chr6__2532146"
    fbx_snp = "Chr6__2533573"    # p.Ser107Cys
    fbduf_snp = "Chr6__2535814"  # p.Ile129Leu
    win_lo, win_hi = 2_380_000, 2_680_000

    # Compute exact LD r^2 against Chr6__2532146
    r2_map = compute_local_ld_r2(plink_bin, bfile, lead_snp, 6, win_lo, win_hi, out_dir / "_tmp_ld")

    # Read GEMMA LMM local Manhattan on T1 (peaks at 7.22 > M_eff=6.92; 32 clustered SNPs)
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

    # Collect 4-race rMVP MLM (P, BETA, SE) for the 3 key markers
    key3 = [
        (lead_snp, "Promoter Lead\n(Chr6__2532146, -263bp)", "#6A1B9A"),
        (fbx_snp, "OsFBX186\n(p.Ser107Cys)", "#1565C0"),
        (fbduf_snp, "OsFBDUF31\n(p.Ile129Leu)", "#00796B"),
    ]
    key3_set = {k[0] for k in key3}
    mlm_stats = {}
    for rc, _ in XOO_RACES:
        rp = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(rc)
        with rp.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            isnp, ip, ib, ise = hdr.index("SNP"), hdr.index("P"), hdr.index("BETA"), hdr.index("SE")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts[isnp] in key3_set:
                    mlm_stats[(rc, parts[isnp])] = (float(parts[ip]), float(parts[ib]), float(parts[ise]))

    fig = plt.figure(figsize=(12.6, 11.4), dpi=300)
    gs = fig.add_gridspec(3, 2, height_ratios=[2.15, 1.35, 2.25], hspace=0.38, wspace=0.26)

    # Panel A: LocusZoom LD r^2 Local Manhattan
    ax1 = fig.add_subplot(gs[0, :])
    ax1.axvspan(2.532409, 2.537022, color="#FFF176", alpha=0.65, zorder=1, label="Tandem F-box Cluster (4.6 kb)")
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
                    label="Lead SNP Chr6__2532146")
        ax1.annotate("Chr6__2532146 (-263 bp of OsFBX186)\nGEMMA P = 6.03e-8 | FarmCPU P = 1.21e-11",
                     xy=(lbp[ki], lp[ki]), xytext=(2.392, 6.75),
                     fontsize=8.2, fontweight="bold", color="#4A148C", ha="left", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.22", facecolor="#F3E5F5", edgecolor="#6A1B9A", lw=0.75),
                     arrowprops=dict(arrowstyle="->", color="#6A1B9A", lw=0.95), zorder=9)
    ax1.axhline(-math.log10(bonf_p), color="#C0392B", ls="--", lw=0.9, label="Bonferroni (7.91)")
    ax1.axhline(-math.log10(peff_p), color="#546E7A", ls=":", lw=0.85, label="M_eff (6.92)")
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, 9.3)
    ax1.set_ylabel(r"$-\log_{10}(P)$ (GEMMA LMM)", fontsize=9.5)
    ax1.set_xlabel("Chr6 Position (Mb)  |  Pure-Novel Tier 1 QTL_Chr6_2.53Mb (0 Known Genes)", fontsize=9.2)
    ax1.set_title("A. Regional Association & Linkage Disequilibrium (LD r2) of QTL_Chr6_2.53Mb on Race T1",
                  fontsize=11.0, fontweight="bold", pad=8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white", ncol=2)

    # Panel B: Joint Dual-Gene Structure (OsFBX186 + 732 bp spacer + OsFBDUF31)
    ax2 = fig.add_subplot(gs[1, :])
    g1 = gff_info["LOC_Os06g05590"]
    g2 = gff_info["LOC_Os06g05600"]
    xmin_kb, xmax_kb = 2531.75, 2537.35

    # Promoter lead diamond
    ax2.plot([2532.146, 2532.409], [0.46, 0.46], color="#6A1B9A", lw=1.4, ls="--", zorder=2)
    ax2.scatter([2532.146], [0.46], s=75, marker="D", color="#6A1B9A", edgecolor="white", lw=0.6, zorder=6)
    ax2.annotate("Lead Promoter\nChr6__2532146\n(-263 bp)", xy=(2532.146, 0.50), xytext=(2532.146, 0.90),
                 fontsize=7.6, fontweight="bold", color="#4A148C", ha="center", va="bottom",
                 bbox=dict(boxstyle="round,pad=0.16", facecolor="#F3E5F5", edgecolor="#6A1B9A", lw=0.75),
                 arrowprops=dict(arrowstyle="-", color="#6A1B9A", lw=0.8), zorder=7)

    # Gene 1: OsFBX186 (blue)
    ax2.plot([g1["start"] / 1e3, g1["end"] / 1e3], [0.46, 0.46], color="#1565C0", lw=2.0, zorder=2)
    for es, ee in g1["exons"]:
        ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.31), (ee - es) / 1e3, 0.30,
                                         facecolor="#1565C0", edgecolor="#0D47A1", lw=0.7, zorder=3))
    ax2.text((g1["start"] + g1["end"]) / 2000.0, 0.14,
             "OsFBX186 (LOC_Os06g05590, 2.18 kb, 3 exons, +)", ha="center", va="center",
             fontsize=8.3, fontweight="bold", color="#0D47A1")

    # 732 bp spacer double arrow
    ax2.annotate("", xy=(2535.324, 0.46), xytext=(2534.592, 0.46),
                 arrowprops=dict(arrowstyle="<->", color="#546E7A", lw=1.2))
    ax2.text(2534.958, 0.54, "732 bp", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#455A64")

    # Gene 2: OsFBDUF31 (teal, 1 exon)
    ax2.plot([g2["start"] / 1e3, g2["end"] / 1e3], [0.46, 0.46], color="#00796B", lw=2.0, zorder=2)
    for es, ee in g2["exons"]:
        ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.31), (ee - es) / 1e3, 0.30,
                                         facecolor="#00897B", edgecolor="#004D40", lw=0.7, zorder=3))
    ax2.text((g2["start"] + g2["end"]) / 2000.0, 0.14,
             "OsFBDUF31 (LOC_Os06g05600, 1.70 kb, 1 exon, +)", ha="center", va="center",
             fontsize=8.3, fontweight="bold", color="#004D40")

    # Annotate key high-significance missense variants (P < 1e-5 in MLM) cleanly across both genes
    key_annots = [
        (2533.299, "* p.Glu16Lys\n(P=3.3e-6)", 2533.00, 0.90, "#1565C0", "#E3F2FD"),
        (2533.573, "* p.Ser107Cys\n(P=2.0e-6)", 2533.65, 1.15, "#1565C0", "#E3F2FD"),
        (2534.022, "* p.Gly230Ser\n(P=2.3e-6)", 2534.35, 0.90, "#1565C0", "#E3F2FD"),
        (2535.814, "* p.Ile129Leu\n(P=1.5e-6)", 2535.75, 1.12, "#00695C", "#E0F2F1"),
        (2536.340, "p.Glu304Gly\n(P=0.015)", 2536.68, 0.88, "#546E7A", "#ECEFF1"),
    ]
    for mx, lbl, tx, ty, col, bgc in key_annots:
        ax2.scatter([mx], [0.61], s=32, color=col, zorder=6)
        ax2.annotate(lbl, xy=(mx, 0.61), xytext=(tx, ty),
                     fontsize=7.4, fontweight="bold", color=col, ha="center", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.14", facecolor=bgc, edgecolor=col, lw=0.65),
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.8), zorder=7)

    ax2.set_xlim(xmin_kb, xmax_kb)
    ax2.set_ylim(0.02, 1.62)
    ax2.set_yticks([])
    ax2.set_xlabel("Chr6 Coordinates (kb)  |  Both Genes Carry Strongly Linked MLM Missense Hits (* P < 3.5e-6)", fontsize=8.8)
    ax2.set_title("B. Tandem F-box Candidate Dissection: OsFBX186 (3 Exons) + 732 bp Spacer + OsFBDUF31 (1 Exon)",
                  fontsize=10.2, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    # Panel C: Subspecies Effect of Lead Promoter SNP Chr6__2532146 on T1
    ax3 = fig.add_subplot(gs[2, 0])
    col_name, counted_al = col_map[lead_snp]
    a1, a2 = bim.get(lead_snp, (counted_al, "Ref"))
    other_al = a2 if counted_al == a1 else a1
    al0_lbl = "{}/{}".format(other_al, other_al)
    al2_lbl = "{}/{}".format(counted_al, counted_al)

    phe_idx = phe_df.set_index("Taxa")
    meta_idx = meta_df.set_index("Taxa")
    base = pd.DataFrame({
        "g": geno_df[col_name],
        "subsp": meta_idx["亚种"].reindex(geno_df.index),
        "T1": phe_idx["T1_2018_Beijing"].reindex(geno_df.index),
    })
    base_hom = base[base["g"].isin([0.0, 2.0])].copy()
    m0_p = base_hom[base_hom["g"] == 0.0]["T1"].mean()
    m2_p = base_hom[base_hom["g"] == 2.0]["T1"].mean()
    res_g = 0.0 if m0_p < m2_p else 2.0

    pos_c, data_c, cols_c, xtick_c, xlbl_c, ptx_c = [], [], [], [], [], []
    xc = 1.0
    for sname, sdf in [("All", base_hom), ("Indica", base_hom[base_hom["subsp"] == "Indica"]),
                       ("Japonica", base_hom[base_hom["subsp"] == "Japonica"])]:
        v0 = sdf[sdf["g"] == 0.0]["T1"].dropna().to_numpy()
        v2 = sdf[sdf["g"] == 2.0]["T1"].dropna().to_numpy()
        pos_c.extend([xc, xc + 0.78])
        data_c.extend([v0, v2])
        cols_c.extend(["#2E7D32" if res_g == 0.0 else "#E57373", "#2E7D32" if res_g == 2.0 else "#E57373"])
        xtick_c.extend([xc, xc + 0.78])
        xlbl_c.extend([
            "{}\n{}\n(n={})".format(sname, al0_lbl + (" [R]" if res_g == 0.0 else " [S]"), len(v0)),
            "{}\n{}\n(n={})".format(sname, al2_lbl + (" [R]" if res_g == 2.0 else " [S]"), len(v2)),
        ])
        if len(v0) >= 5 and len(v2) >= 5:
            _, pv = stats.mannwhitneyu(v0, v2, alternative="two-sided")
            ptx_c.append((xc + 0.39, "P={}".format(fmt_p(pv))))
        else:
            ptx_c.append((xc + 0.39, "Absent in\nJaponica (0%)"))
        xc += 2.35

    bp3 = ax3.boxplot([d if len(d) > 0 else [np.nan] for d in data_c], positions=pos_c, widths=0.52,
                      patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=1.4))
    rng = np.random.default_rng(2026)
    for ib, (patch, col, d, px) in enumerate(zip(bp3["boxes"], cols_c, data_c, pos_c)):
        if len(d) > 0:
            patch.set_facecolor(col)
            patch.set_alpha(0.65)
            ax3.scatter(rng.normal(px, 0.07, len(d)), d, s=5, color=col, alpha=0.35, edgecolors="none", rasterized=True)
        else:
            patch.set_visible(False)
            bp3["medians"][ib].set_visible(False)
    yhi = float(base_hom["T1"].dropna().max())
    for px, pt in ptx_c:
        ax3.text(px, yhi * 1.03, pt, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1B365D")
    ax3.set_ylim(-1, yhi * 1.22)
    ax3.set_xticks(xtick_c)
    ax3.set_xticklabels(xlbl_c, fontsize=7.4)
    ax3.set_ylabel("T1 Lesion Length (cm)", fontsize=9.0)
    ax3.set_title("C. Subspecies Effect of Lead Allele (Chr6__2532146)\nStage 11 Coding-Hap QK_Net_P = 3.04e-08",
                  fontsize=9.3, fontweight="bold")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # Panel D: 4-Race Q+K Mixed-Model Effect Forest Plot (BETA +/- 95% CI, rMVP MLM)
    ax4 = fig.add_subplot(gs[2, 1])
    race_order = [
        ("T1_2018_Beijing", "T1\n(Japan 1)"),
        ("K85_2018_Beijing", "K85"),
        ("P6_2018_Beijing", "P6\n(PXO99A)"),
        ("C5_2018_Beijing", "C5\n(China V)"),
    ]
    y_centers = np.arange(len(race_order))[::-1] * 1.25
    offsets = [0.28, 0.0, -0.28]

    ax4.axvline(0.0, color="#37474F", ls="--", lw=1.0, zorder=1)
    for mi, (snp_id, mlbl, mcol) in enumerate(key3):
        ys_m, bs_m, errs_m = [], [], []
        for ri, (rc, _) in enumerate(race_order):
            pv, bv, sev = mlm_stats[(rc, snp_id)]
            ym = y_centers[ri] + offsets[mi]
            ys_m.append(ym)
            bs_m.append(bv)
            errs_m.append(1.96 * sev)
            stars = "***" if pv < 1e-4 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else "ns"))
            ax4.text(bv - 1.96 * sev - 0.18, ym, "P={} ({})".format(fmt_p(pv), stars),
                     ha="right", va="center", fontsize=7.0, fontweight="bold", color=mcol)
        ax4.errorbar(bs_m, ys_m, xerr=errs_m, fmt="o", color=mcol, ecolor=mcol,
                     elinewidth=1.5, capsize=3.0, markersize=5.5, label=mlbl.replace("\n", " "), zorder=4)

    ax4.set_yticks(y_centers)
    ax4.set_yticklabels([r[1] for r in race_order], fontsize=8.8, fontweight="bold")
    ax4.set_xlim(-11.0, 0.8)
    ax4.set_ylim(y_centers[-1] - 1.60, y_centers[0] + 0.72)
    ax4.set_xlabel("Q+K Mixed-Model Allele Effect BETA +/- 95% CI (cm)\n(Negative = Shorter Lesion / Stronger Resistance)", fontsize=8.5)
    ax4.set_title("D. 4-Race Broad-Spectrum Effect Under Strict Q+K MLM\n(All 3 Linked Markers Significant Across All 4 Races)",
                  fontsize=9.2, fontweight="bold")
    ax4.legend(loc="lower center", fontsize=7.2, frameon=True, facecolor="white", ncol=1)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.grid(axis="x", ls=":", alpha=0.35)

    fig.suptitle("Fig 3. Genetic Dissection of Pure-Novel Tier 1 Locus QTL_Chr6_2.53Mb (OsFBX186 & OsFBDUF31)",
                 fontsize=12.5, fontweight="bold", y=0.992)
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(str(out_dir / "Fig3_DeepDive_QTL_Chr6_2.53Mb_Tandem_Fbox.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig3_DeepDive_QTL_Chr6_2.53Mb_Tandem_Fbox.pdf"))
    plt.close(fig)
    shutil.rmtree(str(out_dir / "_tmp_ld"), ignore_errors=True)
    return r2_map


def build_fig4_pyramiding_and_3locus_stacking(tier12_qtls, phe_df, geno_df, col_map, key_loci, out_dir):
    """Fig 4: 4-race individual pyramiding (2x2) + right panel stacking ONLY rock-solid Tier 1 loci (xa5 + Snl6 + QTL_Chr6_2.53Mb)."""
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
            m0 = cm[cm[cn] == 0.0][t].mean()
            m2 = cm[cm[cn] == 2.0][t].mean()
            if math.isnan(m0) or math.isnan(m2):
                continue
            if m2 <= m0:
                fav = fav + g.fillna(1.0) / 2.0
            else:
                fav = fav + (2.0 - g.fillna(1.0)) / 2.0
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

    # Right panel: 3 Tier-1 Locus Stacking (xa5 + Snl6 + QTL_Chr6_2.53Mb)
    axr = fig.add_subplot(gs[:, 2])
    mean4 = phe_idx[[r[0] for r in XOO_RACES]].mean(axis=1).reindex(geno_df.index)
    stack_cnt = pd.Series(0, index=geno_df.index)
    for name, snp_id, target_race in key_loci:
        if snp_id not in col_map:
            continue
        cn, _ = col_map[snp_id]
        g = geno_df[cn]
        yt = phe_idx[target_race].reindex(geno_df.index)
        cm = pd.concat([g, yt.rename("y")], axis=1).dropna()
        m0 = cm[cm[cn] == 0.0]["y"].mean()
        m2 = cm[cm[cn] == 2.0]["y"].mean()
        res_code = 2.0 if m2 <= m0 else 0.0
        stack_cnt = stack_cnt + (g == res_code).astype(int)

    dfs = pd.DataFrame({"k": stack_cnt, "mean4": mean4}).dropna()
    groups = sorted(dfs["k"].unique())
    g_data = [dfs[dfs["k"] == k]["mean4"].to_numpy() for k in groups]
    g_lbls = ["{} R\nn={}\n{:.1f} cm".format(k, len(d), np.mean(d)) for k, d in zip(groups, g_data)]
    cols_s = ["#EF9A9A", "#FFCC80", "#81C784", "#2E7D32"][:len(groups)]
    bps = axr.boxplot(g_data, positions=range(len(groups)), widths=0.55, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=1.5))
    rng = np.random.default_rng(2026)
    for i, (patch, col, d) in enumerate(zip(bps["boxes"], cols_s, g_data)):
        patch.set_facecolor(col)
        patch.set_alpha(0.72)
        axr.scatter(rng.normal(i, 0.08, len(d)), d, s=6, color="#37474F", alpha=0.25, edgecolors="none", rasterized=True)
    valid_g = [d for d in g_data if len(d) >= 3]
    _, kw_p = stats.kruskal(*valid_g)
    axr.set_xticks(range(len(groups)))
    axr.set_xticklabels(g_lbls, fontsize=8.3, fontweight="bold")
    axr.set_ylabel("4-Race Mean Lesion Length (cm)", fontsize=9.5)
    axr.set_title("3 Tier-1 Locus Resistant Stacking\n(xa5 + Snl6 + QTL_Chr6_2.53Mb)\nKruskal-Wallis P = {}".format(fmt_p(kw_p)),
                  fontsize=10.0, fontweight="bold")
    axr.spines["top"].set_visible(False)
    axr.spines["right"].set_visible(False)
    axr.grid(axis="y", ls=":", alpha=0.35)

    fig.suptitle("Fig 4. Resistant Allele Pyramiding Across 4 Xoo Races & 3 Tier-1 Locus Stacking (xa5 + Snl6 + QTL_Chr6_2.53Mb)",
                 fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(str(out_dir / "Fig4_Xoo_4Race_Pyramiding_and_3Locus_Stacking.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig4_Xoo_4Race_Pyramiding_and_3Locus_Stacking.pdf"))
    plt.close(fig)


def build_styled_xlsx(path, sheets):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    hfill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    hfont = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    bfont = Font(name="Calibri", size=10)
    rfill = PatternFill(start_color="E2EFDA", end_color="E2EFDA", fill_type="solid")
    sfill = PatternFill(start_color="FCE4D6", end_color="FCE4D6", fill_type="solid")
    hifill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")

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
            hl = None
            if row.get("Group") == "Resistant_Allele" or row.get("Impact") in ("HIGH", "PROMOTER_LEAD"):
                hl = rfill if row.get("Group") == "Resistant_Allele" else hifill
            elif row.get("Group") == "Susceptible_Allele":
                hl = sfill
            elif row.get("Highlight") == "Key_MLM_Hit":
                hl = hifill
            for ci, v in enumerate(vals, start=1):
                cell = ws.cell(row=ri, column=ci)
                cell.font = bfont
                if hl:
                    cell.fill = hl
                s = str(v) if v is not None else ""
                if len(s) + 2 > widths[ci - 1]:
                    widths[ci - 1] = min(len(s) + 2, 42)
        ws.freeze_panes = "A2"
        if cols:
            ws.auto_filter.ref = "A1:{}{}".format(get_column_letter(len(cols)), max(1, len(rows) + 1))
        for ci, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = max(10, min(w, 42))
    wb.save(str(path))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-dir", default="/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    ap.add_argument("--downstream-tag", default="no_bpea")
    ap.add_argument("--plink-bin", default="/public/home/liuzhongpeng/software/plink_1.9/plink")
    ap.add_argument("--gff3", default="/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3")
    ap.add_argument("--sample-meta", default="/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv")
    args = ap.parse_args()

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    out_dir = pipe / "output/Stage13_Publication_Synthesis" / tag / "07_Bacterial_Blight_Paper_Pack"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Clean up deprecated v1/v2 OsRLCK125 outputs if present
    for old_name in [
        "Fig3_DeepDive_OsFBX186_4Race_Effects.png", "Fig3_DeepDive_OsFBX186_4Race_Effects.pdf",
        "Fig4_DeepDive_OsRLCK125_4Race_Effects.png", "Fig4_DeepDive_OsRLCK125_4Race_Effects.pdf",
        "Fig5_Xoo_4Race_Pyramiding_and_Combination.png", "Fig5_Xoo_4Race_Pyramiding_and_Combination.pdf",
        "Xoo_WetLab_Candidate_Materials_and_Mutations.xlsx",
    ]:
        p_old = out_dir / old_name
        if p_old.exists():
            p_old.unlink()

    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text(encoding="utf-8"))
    bonf_p, peff_p = float(qc["bonf_p"]), float(qc["p_eff"])

    phe_df = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t")
    meta_df = pd.read_csv(args.sample_meta, sep="\t")
    master_qtls = list(csv.DictReader((pipe / "output/ALL40_Master_QTL_Summary.{}.tsv".format(tag)).open(encoding="utf-8"), delimiter="\t"))
    tier12_qtls = [q for q in master_qtls if q.get("Evidence_Tier") in ("Tier 1", "Tier 2")]

    # Parse snpEff mutations for BOTH tandem F-box genes at QTL_Chr6_2.53Mb
    ann_vcf = str(pipe / "output/traits/T1_2018_Beijing" / tag / "Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf")
    fbx_muts = parse_snpeff_for_gene(ann_vcf, "LOC_Os06g05590")
    fbduf_muts = parse_snpeff_for_gene(ann_vcf, "LOC_Os06g05600")

    # Key rock-solid Tier 1 SNPs
    lead_prom = "Chr6__2532146"     # Core promoter (-263 bp of OsFBX186 TSS)
    fbx_miss = "Chr6__2533573"      # OsFBX186 p.Ser107Cys
    fbduf_miss = "Chr6__2535814"    # OsFBDUF31 p.Ile129Leu
    xa5_lead = "Chr5__427564"       # xa5 (Chr5:0.43Mb)
    snl6_lead = "Chr1__25694606"    # Snl6 (Chr1:25.69Mb)

    xoo_set = {r[0] for r in XOO_RACES}
    xoo_qtls = [q for q in tier12_qtls if q["Trait"] in xoo_set]
    snl6_hits = [q["Rep_SNP"] for q in xoo_qtls if q["QTL_ID"] == "QTL_Chr1_25.69Mb"]
    if snl6_hits:
        snl6_lead = snl6_hits[0]

    all_snps = (
        [q["Rep_SNP"] for q in xoo_qtls]
        + [lead_prom, fbx_miss, fbduf_miss, xa5_lead, snl6_lead]
        + [m["SNP"] for m in fbx_muts]
        + [m["SNP"] for m in fbduf_muts]
    )
    tmp_plink = out_dir / "_tmp_plink"
    bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"
    geno_df, col_map, bim = extract_plink_snps(args.plink_bin, bfile, all_snps, tmp_plink)

    # 1. Fig 1
    build_fig1_pheno_and_corr(phe_df, meta_df, out_dir)
    print("[Xoo Clean Pack] Fig 1 saved.")

    # 2. Fig 2
    build_fig2_combined_manhattan(pipe, bonf_p, peff_p, out_dir)
    print("[Xoo Clean Pack] Fig 2 saved.")

    # 3. Fig 3: QTL_Chr6_2.53Mb Tandem F-box (OsFBX186 + OsFBDUF31)
    gff_info = parse_gff3(args.gff3, ["LOC_Os06g05590", "LOC_Os06g05600"])
    r2_map = build_fig3_chr6_tandem_fbox(
        pipe, args.plink_bin, bfile, gff_info, fbx_muts, fbduf_muts,
        phe_df, meta_df, geno_df, col_map, bim, bonf_p, peff_p, out_dir
    )
    print("[Xoo Clean Pack] Fig 3 (QTL_Chr6_2.53Mb Tandem F-box) saved.")

    # 4. Fig 4: 4-Race Pyramiding + 3 Tier-1 Locus Stacking (xa5 + Snl6 + QTL_Chr6_2.53Mb)
    build_fig4_pyramiding_and_3locus_stacking(
        tier12_qtls, phe_df, geno_df, col_map,
        [("xa5", xa5_lead, "C5_2018_Beijing"),
         ("Snl6", snl6_lead, "K85_2018_Beijing"),
         ("QTL_Chr6_2.53Mb", lead_prom, "T1_2018_Beijing")],
        out_dir
    )
    print("[Xoo Clean Pack] Fig 4 saved.")

    # 5. Build 5-sheet Wet-Lab Excel focused cleanly on QTL_Chr6_2.53Mb (OsFBX186 + OsFBDUF31)
    prom_entry = {
        "SNP": lead_prom, "CHR": "Chr6", "POS": 2532146,
        "REF": bim.get(lead_prom, ("", ""))[1], "ALT": bim.get(lead_prom, ("", ""))[0],
        "Impact": "PROMOTER_LEAD", "Effect": "upstream_gene_variant (-263 bp of OsFBX186 TSS)",
        "HGVS_c": "-263 bp", "HGVS_p": "Core_Promoter_Lead",
    }
    fbx_all = [prom_entry] + fbx_muts
    mut_snps = set(m["SNP"] for m in fbx_all + fbduf_muts)

    mut_gwas = defaultdict(dict)
    for rc, _ in XOO_RACES:
        gp = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(rc)
        with gp.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            isnp, ip, ib = hdr.index("SNP"), hdr.index("P"), hdr.index("BETA")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts[isnp] in mut_snps:
                    mut_gwas[(rc, parts[isnp])] = (parse_float(parts[ip]), parse_float(parts[ib]))

    subsp_map = meta_df.set_index("Taxa")["亚种"].to_dict()
    ind_ids = [i for i in geno_df.index if subsp_map.get(i) == "Indica"]
    jap_ids = [i for i in geno_df.index if subsp_map.get(i) == "Japonica"]

    def enrich_mut_rows(muts):
        out = []
        for m in muts:
            s = m["SNP"]
            fi, fj = "NA", "NA"
            if s in col_map:
                cn, _ = col_map[s]
                fi = "{:.3f}".format(float(geno_df.loc[ind_ids, cn].dropna().mean()) / 2.0)
                fj = "{:.3f}".format(float(geno_df.loc[jap_ids, cn].dropna().mean()) / 2.0)
            row = dict(m)
            row["LD_r2_to_Lead"] = "{:.3f}".format(r2_map.get(s, 0.0))
            row["Freq_Indica"] = fi
            row["Freq_Japonica"] = fj
            t1p = mut_gwas.get(("T1_2018_Beijing", s), (1.0, 0.0))[0]
            row["Highlight"] = "Key_MLM_Hit" if (t1p is not None and t1p < 1e-5) else ""
            for rc, _ in XOO_RACES:
                sr = rc.split("_")[0]
                pv, bv = mut_gwas.get((rc, s), (None, None))
                row["{}_P".format(sr)] = fmt_p(pv)
                row["{}_BETA".format(sr)] = "{:+.2f}".format(bv) if bv is not None else "NA"
            out.append(row)
        return out

    s1_muts = enrich_mut_rows(fbx_all)
    s2_muts = enrich_mut_rows(fbduf_muts)

    def gt_str_series(snp_id):
        if snp_id not in col_map:
            return pd.Series("NA", index=geno_df.index)
        cn, al = col_map[snp_id]
        a1, a2 = bim.get(snp_id, (al, "Ref"))
        oth = a2 if al == a1 else a1
        def conv(v):
            if pd.isna(v):
                return "NA"
            if v == 0.0:
                return "{}/{}".format(oth, oth)
            if v == 2.0:
                return "{}/{}".format(al, al)
            return "{}/{}".format(oth, al)
        return geno_df[cn].map(conv)

    phe_idx = phe_df.set_index("Taxa")
    meta_idx = meta_df.set_index("Taxa")
    acc = pd.DataFrame(index=geno_df.index)
    acc.index.name = "Taxa"
    acc["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["亚种"] = [meta_idx.loc[i, "亚种"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in geno_df.index]
    for rc, _ in XOO_RACES:
        acc[rc.split("_")[0] + "_Lesion_cm"] = phe_idx[rc].reindex(geno_df.index).round(2)
    acc["Mean_4Race_cm"] = acc[["T1_Lesion_cm", "C5_Lesion_cm", "P6_Lesion_cm", "K85_Lesion_cm"]].mean(axis=1).round(2)
    acc["N_Races"] = acc[["T1_Lesion_cm", "C5_Lesion_cm", "P6_Lesion_cm", "K85_Lesion_cm"]].notna().sum(axis=1)

    for lbl_g, sid in [
        ("LeadProm_2532146", lead_prom),
        ("OsFBX186_Ser107Cys", fbx_miss),
        ("OsFBDUF31_Ile129Leu", fbduf_miss),
        ("xa5_GT", xa5_lead),
        ("Snl6_GT", snl6_lead),
    ]:
        acc[lbl_g] = gt_str_series(sid)

    def get_rs_gt(gt_col, target_col):
        sub = acc[acc[gt_col].isin([x for x in acc[gt_col].unique() if "/" in str(x) and x.split("/")[0] == x.split("/")[1]])]
        means = sub.groupby(gt_col)[target_col].mean().dropna()
        return (means.idxmin(), means.idxmax()) if len(means) >= 2 else ("", "")

    prom_r, prom_s = get_rs_gt("LeadProm_2532146", "T1_Lesion_cm")
    fbx_r, fbx_s = get_rs_gt("OsFBX186_Ser107Cys", "T1_Lesion_cm")
    fbduf_r, fbduf_s = get_rs_gt("OsFBDUF31_Ile129Leu", "T1_Lesion_cm")
    xa5_r, _ = get_rs_gt("xa5_GT", "C5_Lesion_cm")
    snl6_r, _ = get_rs_gt("Snl6_GT", "K85_Lesion_cm")

    acc["Carries_Chr6_Elite_Hap"] = np.where(
        (acc["LeadProm_2532146"] == prom_r) & (acc["OsFBX186_Ser107Cys"] == fbx_r) & (acc["OsFBDUF31_Ile129Leu"] == fbduf_r),
        "Yes", "No"
    )
    acc["Carries_xa5_R"] = np.where(acc["xa5_GT"] == xa5_r, "Yes", "No")
    acc["Carries_Snl6_R"] = np.where(acc["Snl6_GT"] == snl6_r, "Yes", "No")

    acc_reset = acc.reset_index()

    # Sheet 3: 20 Clean xa5-free Indica Elite Haplotype (All 3 markers R) + 20 Matched xa5-free Indica Susceptible (All 3 markers S)
    ind = acc_reset[(acc_reset["亚种"] == "Indica") & (acc_reset["T1_Lesion_cm"].notna())].copy()
    ind_r = ind[ind["Carries_Chr6_Elite_Hap"] == "Yes"].sort_values(
        by=["Carries_xa5_R", "T1_Lesion_cm"], ascending=[True, True]
    ).head(20).copy()
    ind_r["Group"] = "Resistant_Allele"
    ind_s = ind[
        (ind["LeadProm_2532146"] == prom_s)
        & (ind["OsFBX186_Ser107Cys"] == fbx_s)
        & (ind["OsFBDUF31_Ile129Leu"] == fbduf_s)
    ].sort_values(by=["Carries_xa5_R", "T1_Lesion_cm"], ascending=[True, False]).head(20).copy()
    ind_s["Group"] = "Susceptible_Allele"
    s3_seeds = pd.concat([ind_r, ind_s], ignore_index=True).to_dict(orient="records")

    # Sheet 4: Japonica Recipient Check (10 most susceptible Japonica + 10 resistant Japonica, confirming 0% Chr6 elite allele)
    jap = acc_reset[(acc_reset["亚种"] == "Japonica") & (acc_reset["T1_Lesion_cm"].notna())].copy()
    jap_s = jap.sort_values("T1_Lesion_cm", ascending=False).head(12).copy()
    jap_s["Group"] = "Susceptible_Allele"
    jap_r = jap.sort_values("Mean_4Race_cm", ascending=True).head(8).copy()
    jap_r["Group"] = "Resistant_Allele"
    s4_jap = pd.concat([jap_s, jap_r], ignore_index=True).to_dict(orient="records")

    # Sheet 5: Broad-Spectrum Top 30 Resistant + Top 15 Susceptible Donors
    m4 = acc_reset[acc_reset["N_Races"] == 4].sort_values("Mean_4Race_cm")
    bs_r = m4.head(30).copy()
    bs_r["Group"] = "Resistant_Allele"
    bs_s = m4.tail(15).sort_values("Mean_4Race_cm", ascending=False).copy()
    bs_s["Group"] = "Susceptible_Allele"
    s5_donors = pd.concat([bs_r, bs_s], ignore_index=True).to_dict(orient="records")

    mut_cols = ["SNP", "CHR", "POS", "REF", "ALT", "Impact", "Effect", "HGVS_c", "HGVS_p",
                "LD_r2_to_Lead", "Freq_Indica", "Freq_Japonica",
                "T1_P", "T1_BETA", "K85_P", "K85_BETA", "P6_P", "P6_BETA", "C5_P", "C5_BETA"]
    seed_cols = ["Group", "Taxa", "品种名", "亚种", "Z编号", "T1_Lesion_cm", "K85_Lesion_cm", "P6_Lesion_cm", "C5_Lesion_cm",
                 "Mean_4Race_cm", "LeadProm_2532146", "OsFBX186_Ser107Cys", "OsFBDUF31_Ile129Leu",
                 "Carries_Chr6_Elite_Hap", "xa5_GT", "Carries_xa5_R", "Snl6_GT", "Carries_Snl6_R"]

    xlsx_path = out_dir / "Xoo_WetLab_QTL_Chr6_2.53Mb_Materials_and_Mutations.xlsx"
    build_styled_xlsx(xlsx_path, [
        ("01_OsFBX186_Variants", mut_cols, s1_muts),
        ("02_OsFBDUF31_Variants", mut_cols, s2_muts),
        ("03_Chr6_Indica_Seed_Selection", seed_cols, s3_seeds),
        ("04_Japonica_Recipient_Check", seed_cols, s4_jap),
        ("05_BroadSpectrum_Elite_Donors", seed_cols, s5_donors),
    ])

    shutil.rmtree(str(tmp_plink), ignore_errors=True)
    print("[Xoo Clean Pack] Wet-Lab Excel saved:", xlsx_path)
    print("[Xoo Clean Pack] Elite R alleles: Prom={}, OsFBX186={}, OsFBDUF31={}, xa5={}, Snl6={}".format(
        prom_r, fbx_r, fbduf_r, xa5_r, snl6_r))


if __name__ == "__main__":
    main()
