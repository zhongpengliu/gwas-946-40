#!/usr/bin/env python3
"""
Batch Generator for 6 Standalone Tier 1 Publication & Wet-Lab Paper Packs (mirroring Bacterial_Blight_Paper_Pack):
  01_Panicle_Grain_Number_Pack  (DSLS_BLUP + SSLS_BLUP: QTL_Chr6_3.54Mb & QTL_Chr6_4.05Mb)
  02_Grain_Width_Pack           (LK_BLUP: QTL_Chr1_39.37Mb OsEXO70)
  03_Plant_Height_Pack          (ZG_BLUP: QTL_Chr1_35.65Mb OsSTK1 + LOC_Os01g61630)
  04_Heading_Date_Pack          (CSQ_field_lowmidlat_BLUP: QTL_Chr1_23.28Mb OsFBL1)
  05_Stigma_Length_Pack         (ZTCD_zBLUP: QTL_Chr3_7.94Mb LTPL117)
  06_Flag_Leaf_Angle_Pack       (JYJD_BLUP: QTL_Chr8_8.67Mb + QTL_Chr3_7.64Mb OsAUX3)

Each track gets its own self-contained folder with:
  - Fig1_Phenotype_and_Subpop.(png|pdf)
  - Fig2_Annotated_Manhattan.(png|pdf)
  - Fig3_DeepDive_<Locus>.(png|pdf)  [LocusZoom LD r2 + Exons/Mutations + Subspecies + Q+K MLM Forest]
  - Fig4_Pyramiding_and_Stacking.(png|pdf)
  - WetLab_<Track>_Materials_and_Mutations.xlsx (4 styled sheets)
  - Supporting_Files/ (Stage04 QQ/Manhattan PNGs + Stage09 LDBlock PDF + Stage12 Report MD & PDFs)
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
                genes[ad["ID"]] = {"chr": p[0], "start": s, "end": e, "strand": strand}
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


def parse_snpeff_for_gene(ann_vcf_path, gene_id):
    muts, seen = [], set()
    with open(ann_vcf_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8 or gene_id not in p[7]:
                continue
            for field in p[7].split(";"):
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
            if row.get("Group") == "Favorable_Allele" or row.get("Impact") == "HIGH":
                hl = rfill if row.get("Group") == "Favorable_Allele" else hifill
            elif row.get("Group") == "Unfavorable_Allele":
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


def plot_fig1_pheno(cfg, phe_df, meta_df, out_dir):
    df = phe_df.merge(meta_df[["Taxa", "亚种"]], on="Taxa", how="left")
    traits = cfg["fig1_traits"]
    rng = np.random.default_rng(2026)

    if len(traits) == 1:
        col, lbl, unit = traits[0]
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=300)
        vals = df[col].dropna().to_numpy()
        ax1.hist(vals, bins=32, color="#1976D2", alpha=0.75, edgecolor="white", lw=0.6)
        ax1.axvline(np.mean(vals), color="#C62828", ls="--", lw=1.4, label="Mean = {:.2f}".format(np.mean(vals)))
        ax1.axvline(np.median(vals), color="#2E7D32", ls="-.", lw=1.4, label="Median = {:.2f}".format(np.median(vals)))
        ax1.set_xlabel("{} ({})".format(lbl, unit), fontsize=9.5, fontweight="bold")
        ax1.set_ylabel("Number of Accessions", fontsize=9.5)
        ax1.set_title("A. Phenotypic Distribution (n={}, H2={})".format(len(vals), cfg["h2"]), fontsize=10.5, fontweight="bold")
        ax1.legend(fontsize=8.5, frameon=True, facecolor="white")
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)

        v_ind = df[df["亚种"] == "Indica"][col].dropna().to_numpy()
        v_jap = df[df["亚种"] == "Japonica"][col].dropna().to_numpy()
        bp = ax2.boxplot([v_ind, v_jap], positions=[1, 2], widths=0.48, patch_artist=True,
                         showfliers=False, medianprops=dict(color="black", lw=1.5))
        for patch, col_c in zip(bp["boxes"], ["#64B5F6", "#E57373"]):
            patch.set_facecolor(col_c)
            patch.set_alpha(0.75)
        ax2.scatter(rng.normal(1, 0.08, len(v_ind)), v_ind, s=6, color="#1565C0", alpha=0.28, edgecolors="none", rasterized=True)
        ax2.scatter(rng.normal(2, 0.08, len(v_jap)), v_jap, s=6, color="#C62828", alpha=0.28, edgecolors="none", rasterized=True)
        _, pv = stats.mannwhitneyu(v_ind, v_jap, alternative="two-sided")
        ymax, ymin = max(v_ind.max(), v_jap.max()), min(v_ind.min(), v_jap.min())
        ysp = max(1.0, ymax - ymin)
        ax2.text(1.5, ymax + ysp * 0.05, "Indica vs Japonica: P = {}".format(fmt_p(pv)),
                 ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#1B365D")
        ax2.set_ylim(ymin - ysp * 0.06, ymax + ysp * 0.18)
        ax2.set_xticks([1, 2])
        ax2.set_xticklabels(["Indica\n(n={}, med={:.2f})".format(len(v_ind), np.median(v_ind)),
                             "Japonica\n(n={}, med={:.2f})".format(len(v_jap), np.median(v_jap))], fontsize=9.0)
        ax2.set_ylabel("{} ({})".format(lbl, unit), fontsize=9.5, fontweight="bold")
        ax2.set_title("B. Indica vs Japonica Subspecies Differentiation", fontsize=10.5, fontweight="bold")
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
    else:
        # 2-trait layout (e.g., DSLS_BLUP + SSLS_BLUP): 2 subspecies boxplots + 1 scatter correlation
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 5.0), dpi=300)
        for ax, (col, lbl, unit) in zip([ax1, ax2], traits[:2]):
            v_ind = df[df["亚种"] == "Indica"][col].dropna().to_numpy()
            v_jap = df[df["亚种"] == "Japonica"][col].dropna().to_numpy()
            bp = ax.boxplot([v_ind, v_jap], positions=[1, 2], widths=0.48, patch_artist=True,
                            showfliers=False, medianprops=dict(color="black", lw=1.5))
            for patch, col_c in zip(bp["boxes"], ["#64B5F6", "#E57373"]):
                patch.set_facecolor(col_c)
                patch.set_alpha(0.75)
            ax.scatter(rng.normal(1, 0.08, len(v_ind)), v_ind, s=5, color="#1565C0", alpha=0.28, edgecolors="none", rasterized=True)
            ax.scatter(rng.normal(2, 0.08, len(v_jap)), v_jap, s=5, color="#C62828", alpha=0.28, edgecolors="none", rasterized=True)
            _, pv = stats.mannwhitneyu(v_ind, v_jap, alternative="two-sided")
            ymax, ymin = max(v_ind.max(), v_jap.max()), min(v_ind.min(), v_jap.min())
            ysp = max(1.0, ymax - ymin)
            ax.text(1.5, ymax + ysp * 0.05, "Indica vs Japonica: P = {}".format(fmt_p(pv)),
                    ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#1B365D")
            ax.set_ylim(ymin - ysp * 0.06, ymax + ysp * 0.18)
            ax.set_xticks([1, 2])
            ax.set_xticklabels(["Indica\n(n={}, med={:.1f})".format(len(v_ind), np.median(v_ind)),
                                "Japonica\n(n={}, med={:.1f})".format(len(v_jap), np.median(v_jap))], fontsize=8.5)
            ax.set_ylabel("{} ({})".format(lbl, unit), fontsize=9.0, fontweight="bold")
            ax.set_title(lbl, fontsize=10.2, fontweight="bold")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
        c1, l1, _ = traits[0]
        c2, l2, _ = traits[1]
        sub = df[[c1, c2, "亚种"]].dropna()
        r_val, p_val = stats.pearsonr(sub[c1], sub[c2])
        for sp, col_c in [("Indica", "#1976D2"), ("Japonica", "#D32F2F")]:
            ss = sub[sub["亚种"] == sp]
            ax3.scatter(ss[c1], ss[c2], s=10, c=col_c, alpha=0.45, edgecolors="none", label=sp, rasterized=True)
        ax3.set_xlabel(l1, fontsize=9.0, fontweight="bold")
        ax3.set_ylabel(l2, fontsize=9.0, fontweight="bold")
        ax3.set_title("Cross-Trait Correlation\nPearson r = {:.3f} (P = {})".format(r_val, fmt_p(p_val)), fontsize=10.2, fontweight="bold")
        ax3.legend(fontsize=8.2, frameon=True, facecolor="white")
        ax3.spines["top"].set_visible(False)
        ax3.spines["right"].set_visible(False)

    fig.suptitle("Fig 1. {} — Phenotypic Distribution & Subspecies Differentiation (n = 926)".format(cfg["title"]),
                 fontsize=12.2, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(out_dir / "Fig1_Phenotype_and_Subpop.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig1_Phenotype_and_Subpop.pdf"))
    plt.close(fig)


def plot_fig2_manhattan(cfg, pipe, bonf_p, peff_p, out_dir):
    rows_spec = cfg["manhattan_rows"]
    n_rows = len(rows_spec)
    fig_h = 5.4 if n_rows == 1 else 8.8
    fig, axes = plt.subplots(n_rows, 1, figsize=(15.5, fig_h), dpi=300, sharex=True)
    if n_rows == 1:
        axes = [axes]
    bonf_y, peff_y = -math.log10(bonf_p), -math.log10(peff_p)

    for ax, rspec in zip(axes, rows_spec):
        t = rspec["trait"]
        rlbl = rspec["label"]
        gpath = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(t)
        xs_e, ys_e, xs_o, ys_o, xs_s, ys_s = [], [], [], [], [], []
        targets = rspec["annots"]
        best_near = defaultdict(lambda: (0.0, 0.0))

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
                    if c == tc and abs(bp - tbp) <= 250_000:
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

        for bc, bbp, is_kn in cfg["manhattan_bands"]:
            bx = CHR_OFFSET[bc] + bbp
            ax.axvspan(bx - 1_500_000, bx + 1_500_000, color="#FFCDD2" if is_kn else "#BBDEFB", alpha=0.36, zorder=0)

        ax.scatter(xs_o, ys_o, s=3.6, c="#2C5E8A", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
        ax.scatter(xs_e, ys_e, s=3.6, c="#8DAEC8", alpha=0.72, edgecolors="none", rasterized=True, zorder=2)
        if xs_s:
            ax.scatter(xs_s, ys_s, s=11.0, c="#D35400", alpha=0.92, edgecolors="none", rasterized=True, zorder=3)
        ax.axhline(bonf_y, color="#C0392B", lw=0.95, ls="--", zorder=4)
        ax.axhline(peff_y, color="#78909C", lw=0.80, ls=":", zorder=4)

        ymax = max([bonf_y + 2.5] + ys_s + ys_o + ys_e)
        for ti, (tc, tbp, tlbl, is_kn, dxf, dyf) in enumerate(targets):
            px, py = best_near.get(ti, (CHR_OFFSET[tc] + tbp, 4.0))
            mcol = "#B71C1C" if is_kn else "#0D47A1"
            bgc = "#FFF5F5" if is_kn else "#EEF5FF"
            ax.scatter([px], [py], s=82 if is_kn else 52, marker="*" if is_kn else "D",
                       color=mcol, edgecolor="white", lw=0.5, zorder=6)
            tx = max(CHR_OFFSET[1] + 8e6, min(TOTAL_SPAN - 15e6, px + dxf * TOTAL_SPAN))
            ty = min(ymax * 1.24, py + dyf * ymax)
            ax.annotate(
                tlbl, xy=(px, py), xytext=(tx, ty),
                fontsize=8.3, fontweight="bold", style="italic" if is_kn else "normal",
                color=mcol, ha="center", va="bottom",
                bbox=dict(boxstyle="round,pad=0.20", facecolor=bgc, edgecolor=mcol, lw=0.7),
                arrowprops=dict(arrowstyle="-", color=mcol, lw=0.85), zorder=7,
            )

        ax.set_ylim(0, ymax * 1.36)
        ax.set_ylabel(r"$-\log_{10}(P)$", fontsize=9.8)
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
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B71C1C", markersize=11, label="Known Classic Gene (Positive Control)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0D47A1", markersize=7, label="Verified Novel Tier 1 Locus"),
    ]
    axes[0].legend(handles=handles, loc="upper right", fontsize=8.2, ncol=2, frameon=True, facecolor="white")
    fig.suptitle("Fig 2. {} — Genome-Wide Association Architecture (rMVP MLM, n = 926)".format(cfg["title"]),
                 fontsize=13.0, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(str(out_dir / "Fig2_Annotated_Manhattan.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig2_Annotated_Manhattan.pdf"))
    plt.close(fig)


def plot_fig3_deepdive(cfg, lspec, pipe, plink_bin, bfile, gff_info, muts_by_gene, phe_df, meta_df, geno_df, col_map, bim, bonf_p, peff_p, out_dir):
    """4-panel publication deep-dive: A=LocusZoom LD r2, B=Exon+Mutations, C=Subspecies Boxplot, D=Multi-Trait Q+K MLM Forest."""
    tr = lspec["trait"]
    chrom = lspec["chr"]
    lead_snp = lspec["lead_snp"]
    key_coding_snp = lspec["key_coding_snp"]
    key_coding_lbl = lspec["key_coding_lbl"]
    gid = lspec["primary_gid"]
    sym = lspec["primary_sym"]
    gd = gff_info[gid]
    g_start, g_end = gd["start"], gd["end"]
    lead_bp = int(lead_snp.split("__")[1])
    center_bp = (g_start + g_end) // 2
    win_lo = max(1, min(center_bp, lead_bp) - 160_000)
    win_hi = max(center_bp, lead_bp) + 160_000

    r2_map = compute_local_ld_r2(plink_bin, bfile, lead_snp, chrom, win_lo, win_hi, out_dir / "_tmp_ld")

    # Use rMVP MLM or GEMMA (whichever is higher at peak, default rmvp_mlm)
    m_use = lspec.get("local_model", "rmvp_mlm")
    gpath = pipe / "output/Stage04_SingleLocus_LMM/std" / "{}.{}.gwas.tsv".format(m_use, tr)
    lbp, lp, lsnp, lr2 = [], [], [], []
    with gpath.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        isnp, ic, ib, ip = hdr.index("SNP"), hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if int(p[ic]) != chrom:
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

    # Collect multi-trait rMVP MLM stats for Panel D forest plot
    forest_traits = lspec["forest_traits"]
    forest_snps = lspec["forest_snps"]  # list of (snp_id, label, color)
    f_snp_set = {s[0] for s in forest_snps}
    mlm_stats = {}
    for ft, _ in forest_traits:
        rp = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(ft)
        if not rp.is_file():
            continue
        with rp.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            isnp, ip, ib, ise = hdr.index("SNP"), hdr.index("P"), hdr.index("BETA"), hdr.index("SE")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts[isnp] in f_snp_set:
                    mlm_stats[(ft, parts[isnp])] = (float(parts[ip]), float(parts[ib]), float(parts[ise]))

    fig = plt.figure(figsize=(12.6, 11.4), dpi=300)
    gs = fig.add_gridspec(3, 2, height_ratios=[2.15, 1.30, 2.30], hspace=0.38, wspace=0.26)

    # Panel A: LocusZoom LD r2
    ax1 = fig.add_subplot(gs[0, :])
    ax1.axvspan(g_start / 1e6, g_end / 1e6, color="#FFF176", alpha=0.70, zorder=1, label="{} Span".format(sym))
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
    ymax_a = max(float(lp.max()) if len(lp) else 8.0, -math.log10(bonf_p) + 0.6)
    if lead_snp in lsnp:
        ki = lsnp.index(lead_snp)
        ax1.scatter([lbp[ki]], [lp[ki]], s=110, marker="D", color="#6A1B9A", edgecolor="white", lw=0.8, zorder=8,
                    label="Lead SNP {}".format(lead_snp))
        x_ann = (win_lo + (win_hi - win_lo) * 0.04) / 1e6
        ax1.annotate("Lead: {} (P = {})\n{}".format(lead_snp, fmt_p(10 ** (-lp[ki])), lspec["lead_note"]),
                     xy=(lbp[ki], lp[ki]), xytext=(x_ann, ymax_a * 0.86),
                     fontsize=8.1, fontweight="bold", color="#4A148C", ha="left", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.20", facecolor="#F3E5F5", edgecolor="#6A1B9A", lw=0.75),
                     arrowprops=dict(arrowstyle="->", color="#6A1B9A", lw=0.9), zorder=9)
    ax1.axhline(-math.log10(bonf_p), color="#C0392B", ls="--", lw=0.9, label="Bonferroni (7.91)")
    ax1.axhline(-math.log10(peff_p), color="#546E7A", ls=":", lw=0.85, label="M_eff (6.92)")
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylim(-0.2, ymax_a * 1.24)
    ax1.set_ylabel(r"$-\log_{10}(P)$ (" + m_use.upper().replace("_", " ") + ")", fontsize=9.5)
    ax1.set_xlabel("Chr{} Position (Mb)  |  {} ({})".format(chrom, lspec["qtl_id"], lspec["ld_note"]), fontsize=9.2)
    ax1.set_title("A. Regional Association & Linkage Disequilibrium (LD r2) of {} on {}".format(lspec["qtl_id"], tr),
                  fontsize=10.8, fontweight="bold", pad=8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white", ncol=2)

    # Panel B: Gene Structure + Fanned-out Coding Mutations
    ax2 = fig.add_subplot(gs[1, :])
    gs_kb, ge_kb = g_start / 1e3, g_end / 1e3
    span_kb = max(0.6, ge_kb - gs_kb)
    pad_kb = span_kb * 0.16
    ax2.plot([gs_kb, ge_kb], [0.46, 0.46], color="#263238", lw=2.0, zorder=2)
    for es, ee in gd["exons"]:
        ax2.add_patch(mpatches.Rectangle((es / 1e3, 0.31), max(0.02, (ee - es) / 1e3), 0.30,
                                         facecolor="#1565C0", edgecolor="#0D47A1", lw=0.65, zorder=3))
    muts = muts_by_gene.get(gid, [])
    key_set = {key_coding_snp}
    top_muts = sorted(muts, key=lambda r: (0 if r["SNP"] in key_set else (1 if r["Impact"] == "HIGH" else 2), r["POS"]))[:6]
    top_muts.sort(key=lambda r: r["POS"])
    nm = len(top_muts)
    if nm > 0:
        xslots = np.linspace(gs_kb - pad_kb * 0.35, ge_kb + pad_kb * 0.35, max(nm, 2)) if nm > 1 else [top_muts[0]["POS"] / 1e3]
        for i_m, mr in enumerate(top_muts):
            mx = mr["POS"] / 1e3
            tx = xslots[i_m] if nm > 1 else mx
            is_hi = mr["Impact"] == "HIGH"
            is_key = mr["SNP"] in key_set
            pcol = "#B71C1C" if is_hi else ("#6A1B9A" if is_key else "#E65100")
            bgc = "#FFEBEE" if is_hi else ("#F3E5F5" if is_key else "#FFF8F0")
            ty = 0.88 + (i_m % 2) * 0.28
            lbl_m = ("HIGH: " if is_hi else ("* " if is_key else "")) + (mr["HGVS_p"] or mr["Effect"])
            ax2.scatter([mx], [0.61], s=36 if (is_hi or is_key) else 22, color=pcol, zorder=5)
            ax2.annotate(lbl_m, xy=(mx, 0.61), xytext=(tx, ty),
                         fontsize=7.6 if (is_hi or is_key) else 7.1, color=pcol, ha="center", va="bottom", fontweight="bold",
                         bbox=dict(boxstyle="round,pad=0.15", facecolor=bgc, edgecolor=pcol, lw=0.75 if (is_hi or is_key) else 0.45),
                         arrowprops=dict(arrowstyle="-", color=pcol, lw=0.8), zorder=6)
    strand_s = "5' -> 3' (+)" if gd["strand"] == "+" else "3' <- 5' (-)"
    ax2.set_xlim(gs_kb - pad_kb * 1.15, ge_kb + pad_kb * 1.15)
    ax2.set_ylim(0.05, 1.56)
    ax2.set_yticks([])
    ax2.set_xlabel("Chr{} Coordinates (kb)  |  {}  |  {} exons, {} HIGH/MOD coding variants".format(
        chrom, strand_s, len(gd["exons"]), len(muts)), fontsize=8.8)
    ax2.set_title("B. Gene Model & Coding Variants: {} ({}) — {}".format(sym, gid, lspec["gene_desc"]),
                  fontsize=9.8, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    # Panel C: Subspecies-Stratified Allele Effect on Target Coding SNP
    ax3 = fig.add_subplot(gs[2, 0])
    plot_snp = key_coding_snp if key_coding_snp in col_map else lead_snp
    col_name, counted_al = col_map[plot_snp]
    a1, a2 = bim.get(plot_snp, (counted_al, "Ref"))
    other_al = a2 if counted_al == a1 else a1
    al0_lbl, al2_lbl = "{}/{}".format(other_al, other_al), "{}/{}".format(counted_al, counted_al)

    phe_idx = phe_df.set_index("Taxa")
    meta_idx = meta_df.set_index("Taxa")
    base = pd.DataFrame({
        "g": geno_df[col_name],
        "subsp": meta_idx["亚种"].reindex(geno_df.index),
        "y": phe_idx[tr].reindex(geno_df.index),
    })
    base_hom = base[base["g"].isin([0.0, 2.0])].copy()
    m0 = base_hom[base_hom["g"] == 0.0]["y"].mean()
    m2 = base_hom[base_hom["g"] == 2.0]["y"].mean()
    # Color higher or lower favorable based on trait direction
    fav_high = cfg.get("fav_high", True)
    fav_g = (2.0 if m2 >= m0 else 0.0) if fav_high else (2.0 if m2 <= m0 else 0.0)

    pos_c, data_c, cols_c, xtick_c, xlbl_c, ptx_c = [], [], [], [], [], []
    xc = 1.0
    for sname, sdf in [("All", base_hom), ("Indica", base_hom[base_hom["subsp"] == "Indica"]),
                       ("Japonica", base_hom[base_hom["subsp"] == "Japonica"])]:
        v0 = sdf[sdf["g"] == 0.0]["y"].dropna().to_numpy()
        v2 = sdf[sdf["g"] == 2.0]["y"].dropna().to_numpy()
        pos_c.extend([xc, xc + 0.78])
        data_c.extend([v0, v2])
        cols_c.extend(["#2E7D32" if fav_g == 0.0 else "#E57373", "#2E7D32" if fav_g == 2.0 else "#E57373"])
        xtick_c.extend([xc, xc + 0.78])
        xlbl_c.extend([
            "{}\n{}\n(n={})".format(sname, al0_lbl + (" [F]" if fav_g == 0.0 else ""), len(v0)),
            "{}\n{}\n(n={})".format(sname, al2_lbl + (" [F]" if fav_g == 2.0 else ""), len(v2)),
        ])
        if len(v0) >= 5 and len(v2) >= 5:
            _, pv = stats.mannwhitneyu(v0, v2, alternative="two-sided")
            ptx_c.append((xc + 0.39, "P={}".format(fmt_p(pv))))
        else:
            ptx_c.append((xc + 0.39, "n<5"))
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
    yall = base_hom["y"].dropna().to_numpy()
    yhi, ylo = float(yall.max()), float(yall.min())
    ysp = max(1.0, yhi - ylo)
    for px, pt in ptx_c:
        ax3.text(px, yhi + ysp * 0.04, pt, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1B365D")
    ax3.set_ylim(ylo - ysp * 0.06, yhi + ysp * 0.22)
    ax3.set_xticks(xtick_c)
    ax3.set_xticklabels(xlbl_c, fontsize=7.3)
    ax3.set_ylabel("{} ({})".format(cfg["short_name"], cfg["unit"]), fontsize=9.0)
    ax3.set_title("C. Subspecies Effect ({})\nStage 11 Coding-Hap QK_Net_P = {}".format(key_coding_lbl, lspec["qk_p"]),
                  fontsize=9.1, fontweight="bold")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # Panel D: Strict Q+K Mixed-Model Standardized Z-score Forest Plot (BETA/SE +/- 1.96 across related traits)
    ax4 = fig.add_subplot(gs[2, 1])
    y_centers = np.arange(len(forest_traits))[::-1] * 1.25
    n_fs = len(forest_snps)
    offsets = np.linspace(0.24, -0.24, n_fs) if n_fs > 1 else [0.0]

    ax4.axvline(0.0, color="#37474F", ls="--", lw=1.0, zorder=1)
    all_z_lo, all_z_hi = -3.0, 3.0
    for mi, (snp_id, mlbl, mcol) in enumerate(forest_snps):
        ys_m, zs_m = [], []
        for ri, (ft, _) in enumerate(forest_traits):
            if (ft, snp_id) not in mlm_stats:
                continue
            pv, bv, sev = mlm_stats[(ft, snp_id)]
            zv = bv / sev if sev > 0 else 0.0
            ym = y_centers[ri] + offsets[mi]
            ys_m.append(ym)
            zs_m.append(zv)
            all_z_lo = min(all_z_lo, zv - 2.6)
            all_z_hi = max(all_z_hi, zv + 2.6)
            stars = "***" if pv < 1e-4 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else "ns"))
            if zv >= 0:
                ax4.text(zv + 2.1, ym, "P={} ({})".format(fmt_p(pv), stars), ha="left", va="center", fontsize=6.9, fontweight="bold", color=mcol)
            else:
                ax4.text(zv - 2.1, ym, "P={} ({})".format(fmt_p(pv), stars), ha="right", va="center", fontsize=6.9, fontweight="bold", color=mcol)
        if ys_m:
            ax4.errorbar(zs_m, ys_m, xerr=1.96, fmt="o", color=mcol, ecolor=mcol,
                         elinewidth=1.5, capsize=3.0, markersize=5.5, label=mlbl, zorder=4)

    span_z = max(6.0, all_z_hi - all_z_lo)
    ax4.set_yticks(y_centers)
    ax4.set_yticklabels([r[1] for r in forest_traits], fontsize=8.4, fontweight="bold")
    ax4.set_xlim(all_z_lo - span_z * 0.24, all_z_hi + span_z * 0.24)
    ax4.set_ylim(y_centers[-1] - 1.55, y_centers[0] + 0.72)
    ax4.set_xlabel("Strict Q+K Mixed-Model Effect Z-score (BETA/SE +/- 1.96)", fontsize=8.5)
    ax4.set_title("D. Multi-Trait Strict Q+K MLM Effect Profile\n(Lead & Coding SNPs Across Related Traits)",
                  fontsize=9.2, fontweight="bold")
    ax4.legend(loc="lower center", fontsize=7.2, frameon=True, facecolor="white", ncol=1)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.grid(axis="x", ls=":", alpha=0.35)

    fig.suptitle("Fig 3. Genetic Dissection of Tier 1 Locus {} — {} ({})".format(lspec["qtl_id"], sym, gid),
                 fontsize=12.4, fontweight="bold", y=0.992)
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    out_stem = lspec["fig3_name"]
    fig.savefig(str(out_dir / (out_stem + ".png")), dpi=300)
    fig.savefig(str(out_dir / (out_stem + ".pdf")))
    plt.close(fig)
    shutil.rmtree(str(out_dir / "_tmp_ld"), ignore_errors=True)
    return r2_map


def plot_fig4_pyramiding(cfg, tier12_qtls, phe_df, geno_df, col_map, out_dir):
    tr = cfg["primary_trait"]
    phe_idx = phe_df.set_index("Taxa")
    y = phe_idx[tr]
    fav_high = cfg.get("fav_high", True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), dpi=300, gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Left: All independent Tier1/2 loci pyramiding
    t_qtls = [q for q in tier12_qtls if q["Trait"] == tr and q["Rep_SNP"] in col_map]
    t_qtls.sort(key=lambda q: parse_float(q["Min_P"]) or 1.0)
    sel = []
    for q in t_qtls:
        c, bp = int(q["CHR"]), int(q["Rep_BP"])
        if any(int(s["CHR"]) == c and abs(int(s["Rep_BP"]) - bp) < 1_000_000 for s in sel):
            continue
        sel.append(q)
        if len(sel) >= 10:
            break
    fav = pd.Series(0.0, index=geno_df.index)
    n_loci = 0
    for q in sel:
        cn, _ = col_map[q["Rep_SNP"]]
        g = geno_df[cn]
        cm = pd.concat([g, y], axis=1).dropna()
        m0, m2 = cm[cm[cn] == 0.0][tr].mean(), cm[cm[cn] == 2.0][tr].mean()
        if math.isnan(m0) or math.isnan(m2):
            continue
        cond = (m2 >= m0) if fav_high else (m2 <= m0)
        fav = fav + (g.fillna(1.0) / 2.0 if cond else (2.0 - g.fillna(1.0)) / 2.0)
        n_loci += 1
    dfp = pd.DataFrame({"nf": fav.round().astype(int), "y": y.reindex(geno_df.index)}).dropna()
    sl, ic, rv, pv, _ = stats.linregress(dfp["nf"], dfp["y"])
    grp = dfp.groupby("nf")["y"].agg(["count", "mean", "sem"]).reset_index()
    gp = grp[grp["count"] >= 5]
    ax1.errorbar(gp["nf"], gp["mean"], yerr=gp["sem"], fmt="o-", color="#1565C0",
                 ecolor="#546E7A", elinewidth=1.3, capsize=3.5, markersize=6.0, lw=2.0)
    xl = np.linspace(gp["nf"].min(), gp["nf"].max(), 40)
    ax1.plot(xl, ic + sl * xl, color="#263238", ls="--", lw=1.1, alpha=0.8)
    y_lo_p = float((gp["mean"] - gp["sem"].fillna(0)).min())
    y_hi_p = float((gp["mean"] + gp["sem"].fillna(0)).max())
    y_sp_p = max(0.5, y_hi_p - y_lo_p)
    for _, gr in gp.iterrows():
        ax1.text(gr["nf"], gr["mean"] + (gr["sem"] if not math.isnan(gr["sem"]) else 0) + y_sp_p * 0.04,
                 "n={}".format(int(gr["count"])), ha="center", va="bottom", fontsize=7.6, color="#455A64")
    ax1.set_ylim(y_lo_p - y_sp_p * 0.14, y_hi_p + y_sp_p * 0.28)
    ax1.set_title("A. Favorable Allele Pyramiding ({} Tier1/2 Loci)\nR2 = {:.3f}, Linear P = {}".format(n_loci, rv ** 2, fmt_p(pv)),
                  fontsize=10.2, fontweight="bold", pad=8)
    ax1.set_xlabel("Number of Favorable Alleles Pyramided", fontsize=9.2, fontweight="bold")
    ax1.set_ylabel("{} ({})".format(cfg["short_name"], cfg["unit"]), fontsize=9.2, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", ls=":", alpha=0.35)

    # Right: Stacking of Top Tier-1 Loci (Known Positive Control + Novel Tier 1)
    stack_loci = cfg["stack_loci"]
    stack_cnt = pd.Series(0, index=geno_df.index)
    for _, snp_id in stack_loci:
        if snp_id not in col_map:
            continue
        cn, _ = col_map[snp_id]
        g = geno_df[cn]
        cm = pd.concat([g, y.rename("y")], axis=1).dropna()
        m0, m2 = cm[cm[cn] == 0.0]["y"].mean(), cm[cm[cn] == 2.0]["y"].mean()
        fav_code = (2.0 if m2 >= m0 else 0.0) if fav_high else (2.0 if m2 <= m0 else 0.0)
        stack_cnt = stack_cnt + (g == fav_code).astype(int)

    dfs = pd.DataFrame({"k": stack_cnt, "y": y.reindex(geno_df.index)}).dropna()
    groups = [k for k in sorted(dfs["k"].unique()) if (dfs["k"] == k).sum() >= 3]
    g_data = [dfs[dfs["k"] == k]["y"].to_numpy() for k in groups]
    g_lbls = ["{} Fav\nn={}\n{:.2f}".format(k, len(d), np.mean(d)) for k, d in zip(groups, g_data)]
    cols_s = ["#EF9A9A", "#FFCC80", "#81C784", "#2E7D32"][:len(groups)]
    bps = ax2.boxplot(g_data, positions=range(len(groups)), widths=0.52, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=1.5))
    rng = np.random.default_rng(2026)
    for i, (patch, col, d) in enumerate(zip(bps["boxes"], cols_s, g_data)):
        patch.set_facecolor(col)
        patch.set_alpha(0.72)
        ax2.scatter(rng.normal(i, 0.08, len(d)), d, s=6, color="#37474F", alpha=0.25, edgecolors="none", rasterized=True)
    _, kw_p = stats.kruskal(*g_data) if len(g_data) >= 2 else (0, 1.0)
    ax2.set_xticks(range(len(groups)))
    ax2.set_xticklabels(g_lbls, fontsize=8.5, fontweight="bold")
    ax2.set_ylabel("{} ({})".format(cfg["short_name"], cfg["unit"]), fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Key Tier-1 Locus Stacking ({})\nKruskal-Wallis P = {}".format(
        " + ".join(x[0] for x in stack_loci), fmt_p(kw_p)), fontsize=10.0, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="y", ls=":", alpha=0.35)

    fig.suptitle("Fig 4. {} — Favorable Allele Pyramiding & Molecular Breeding Stacking".format(cfg["title"]),
                 fontsize=12.4, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(out_dir / "Fig4_Pyramiding_and_Stacking.png"), dpi=300)
    fig.savefig(str(out_dir / "Fig4_Pyramiding_and_Stacking.pdf"))
    plt.close(fig)


def build_track_pack(cfg, pipe, tag, plink_bin, bfile, gff_path, phe_df, meta_df, tier12_qtls, base_out):
    out_dir = base_out / cfg["folder"]
    out_dir.mkdir(parents=True, exist_ok=True)
    sup_dir = out_dir / "Supporting_Files"
    sup_dir.mkdir(parents=True, exist_ok=True)

    tr = cfg["primary_trait"]
    qc = json.loads((pipe / "output/Stage01_GenotypeQC/qc_metrics.json").read_text(encoding="utf-8"))
    bonf_p, peff_p = float(qc["bonf_p"]), float(qc["p_eff"])

    # Parse GFF3 & snpEff for all target genes in this track
    all_gids = [ls["primary_gid"] for ls in cfg["deep_loci"]] + cfg.get("extra_gids", [])
    gff_info = parse_gff3(gff_path, all_gids)
    ann_vcf = str(pipe / "output/traits" / tr / tag / "Stage10_Functional_MultiOmics/snpeff/tier12_all.ann.vcf")
    muts_by_gene = {g: parse_snpeff_for_gene(ann_vcf, g) for g in all_gids}

    # Collect all SNPs needed for PLINK extraction
    t_qtls = [q for q in tier12_qtls if q["Trait"] == tr]
    all_snps = [q["Rep_SNP"] for q in t_qtls]
    for ls in cfg["deep_loci"]:
        all_snps.extend([ls["lead_snp"], ls["key_coding_snp"]])
        all_snps.extend([s[0] for s in ls["forest_snps"]])
    for _, sid in cfg["stack_loci"]:
        all_snps.append(sid)
    for ms in muts_by_gene.values():
        all_snps.extend([m["SNP"] for m in ms])

    tmp_plink = out_dir / "_tmp_plink"
    geno_df, col_map, bim = extract_plink_snps(plink_bin, bfile, all_snps, tmp_plink)

    # 1. Fig 1
    plot_fig1_pheno(cfg, phe_df, meta_df, out_dir)
    # 2. Fig 2
    plot_fig2_manhattan(cfg, pipe, bonf_p, peff_p, out_dir)
    # 3. Fig 3 (one per deep_locus)
    r2_all = {}
    for ls in cfg["deep_loci"]:
        r2_m = plot_fig3_deepdive(cfg, ls, pipe, plink_bin, bfile, gff_info, muts_by_gene, phe_df, meta_df, geno_df, col_map, bim, bonf_p, peff_p, out_dir)
        r2_all.update(r2_m)
    # 4. Fig 4
    plot_fig4_pyramiding(cfg, tier12_qtls, phe_df, geno_df, col_map, out_dir)

    # 5. Build 4-sheet Wet-Lab Excel for this track
    # Collect rMVP MLM stats for all coding SNPs
    mut_snps = {m["SNP"] for ms in muts_by_gene.values() for m in ms}
    gwas_p = pipe / "output/Stage04_SingleLocus_LMM/std" / "rmvp_mlm.{}.gwas.tsv".format(tr)
    mut_gwas = {}
    with gwas_p.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        isnp, ip, ib = hdr.index("SNP"), hdr.index("P"), hdr.index("BETA")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[isnp] in mut_snps:
                mut_gwas[parts[isnp]] = (parse_float(parts[ip]), parse_float(parts[ib]))

    subsp_map = meta_df.set_index("Taxa")["亚种"].to_dict()
    ind_ids = [i for i in geno_df.index if subsp_map.get(i) == "Indica"]
    jap_ids = [i for i in geno_df.index if subsp_map.get(i) == "Japonica"]

    s1_rows = []
    for g in all_gids:
        for m in muts_by_gene.get(g, []):
            s = m["SNP"]
            fi, fj = "NA", "NA"
            if s in col_map:
                cn, _ = col_map[s]
                fi = "{:.3f}".format(float(geno_df.loc[ind_ids, cn].dropna().mean()) / 2.0)
                fj = "{:.3f}".format(float(geno_df.loc[jap_ids, cn].dropna().mean()) / 2.0)
            pv, bv = mut_gwas.get(s, (None, None))
            s1_rows.append({
                "Gene_ID": g, "SNP": s, "CHR": m["CHR"], "POS": m["POS"],
                "REF": m["REF"], "ALT": m["ALT"], "Impact": m["Impact"],
                "Effect": m["Effect"], "HGVS_c": m["HGVS_c"], "HGVS_p": m["HGVS_p"],
                "LD_r2_to_Lead": "{:.3f}".format(r2_all.get(s, 0.0)),
                "Freq_Indica": fi, "Freq_Japonica": fj,
                "MLM_P": fmt_p(pv), "MLM_BETA": "{:+.3f}".format(bv) if bv is not None else "NA",
                "Highlight": "Key_MLM_Hit" if (pv is not None and pv < 1e-4) else "",
            })

    def gt_str(snp_id):
        if snp_id not in col_map:
            return pd.Series("NA", index=geno_df.index)
        cn, al = col_map[snp_id]
        a1, a2 = bim.get(snp_id, (al, "Ref"))
        oth = a2 if al == a1 else a1
        return geno_df[cn].map(lambda v: "NA" if pd.isna(v) else ("{}/{}".format(oth, oth) if v == 0 else ("{}/{}".format(al, al) if v == 2 else "{}/{}".format(oth, al))))

    phe_idx = phe_df.set_index("Taxa")
    meta_idx = meta_df.set_index("Taxa")
    acc = pd.DataFrame(index=geno_df.index)
    acc.index.name = "Taxa"
    acc["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["亚种"] = [meta_idx.loc[i, "亚种"] if i in meta_idx.index else "" for i in geno_df.index]
    acc["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in geno_df.index]
    acc[tr] = phe_idx[tr].reindex(geno_df.index).round(2)

    main_ls = cfg["deep_loci"][0]
    key_snp = main_ls["key_coding_snp"] if main_ls["key_coding_snp"] in col_map else main_ls["lead_snp"]
    acc["Target_GT"] = gt_str(key_snp)
    ctrl_lbl, ctrl_snp = cfg["stack_loci"][0]
    acc[ctrl_lbl + "_GT"] = gt_str(ctrl_snp)

    fav_high = cfg.get("fav_high", True)
    hom = acc[acc["Target_GT"].isin([x for x in acc["Target_GT"].unique() if "/" in str(x) and x.split("/")[0] == x.split("/")[1]])]
    means = hom.groupby("Target_GT")[tr].mean().dropna()
    fav_gt = (means.idxmax() if fav_high else means.idxmin()) if len(means) >= 2 else ""
    unfav_gt = (means.idxmin() if fav_high else means.idxmax()) if len(means) >= 2 else ""
    acc["Carries_Favorable"] = np.where(acc["Target_GT"] == fav_gt, "Yes", "No")

    acc_r = acc.reset_index()
    # Sheet 2: Indica matched seed selection (15 Favorable + 15 Unfavorable)
    ind_df = acc_r[(acc_r["亚种"] == "Indica") & (acc_r[tr].notna())].copy()
    ind_f = ind_df[ind_df["Target_GT"] == fav_gt].sort_values(tr, ascending=not fav_high).head(15).copy()
    ind_f["Group"] = "Favorable_Allele"
    ind_u = ind_df[ind_df["Target_GT"] == unfav_gt].sort_values(tr, ascending=fav_high).head(15).copy()
    ind_u["Group"] = "Unfavorable_Allele"
    s2_rows = pd.concat([ind_f, ind_u], ignore_index=True).to_dict(orient="records")

    # Sheet 3: Japonica matched seed selection (15 Favorable + 15 Unfavorable)
    jap_df = acc_r[(acc_r["亚种"] == "Japonica") & (acc_r[tr].notna())].copy()
    jap_f = jap_df[jap_df["Target_GT"] == fav_gt].sort_values(tr, ascending=not fav_high).head(15).copy()
    jap_f["Group"] = "Favorable_Allele"
    jap_u = jap_df[jap_df["Target_GT"] == unfav_gt].sort_values(tr, ascending=fav_high).head(15).copy()
    jap_u["Group"] = "Unfavorable_Allele"
    s3_rows = pd.concat([jap_f, jap_u], ignore_index=True).to_dict(orient="records")

    # Sheet 4: Extreme Elite Donors (Top 25 Favorable + Top 15 Unfavorable across 926)
    valid = acc_r[acc_r[tr].notna()].sort_values(tr, ascending=not fav_high)
    el_f = valid.head(25).copy(); el_f["Group"] = "Favorable_Allele"
    el_u = valid.tail(15).sort_values(tr, ascending=fav_high).copy(); el_u["Group"] = "Unfavorable_Allele"
    s4_rows = pd.concat([el_f, el_u], ignore_index=True).to_dict(orient="records")

    mut_cols = ["Gene_ID", "SNP", "CHR", "POS", "REF", "ALT", "Impact", "Effect", "HGVS_c", "HGVS_p",
                "LD_r2_to_Lead", "Freq_Indica", "Freq_Japonica", "MLM_P", "MLM_BETA"]
    seed_cols = ["Group", "Taxa", "品种名", "亚种", "Z编号", tr, "Target_GT", "Carries_Favorable", ctrl_lbl + "_GT"]

    xlsx_p = out_dir / "WetLab_{}_Materials_and_Mutations.xlsx".format(cfg["short_id"])
    build_styled_xlsx(xlsx_p, [
        ("01_Coding_Variants", mut_cols, s1_rows),
        ("02_Indica_Seed_Selection", seed_cols, s2_rows),
        ("03_Japonica_Seed_Selection", seed_cols, s3_rows),
        ("04_Extreme_Elite_Donors", seed_cols, s4_rows),
    ])

    # 6. Copy supporting Stage04 QQ/Manhattan, Stage09 LD Block PDF, and Stage12 Report
    for m in ("rmvp_mlm", "gemma_lmm"):
        for suf in ("qq.png", "manhattan.png"):
            src = pipe / "output/Stage04_SingleLocus_LMM/figures/{}.{}_{}".format(m, tr, suf)
            if src.is_file():
                shutil.copy2(str(src), str(sup_dir / src.name))
    for ls in cfg["deep_loci"]:
        ld_dir = pipe / "output/traits" / tr / tag / "Stage09_FineMapping_Audit/ldblock"
        for pdf in ld_dir.glob("{}*.pdf".format(ls["qtl_id"])):
            shutil.copy2(str(pdf), str(sup_dir / "{}_{}".format(tr, pdf.name)))
    s12_dir = pipe / "output/traits" / tr / tag / "Stage12_Final_Delivery"
    for fn in ("Final_Integrated_GWAS_Report.md", "Fig1_Multimodel_Consensus.pdf", "Fig2_FineMapping_Gene_Triangulation.pdf", "Fig3_Candidate_Haplotype_Effects.pdf"):
        src = s12_dir / fn
        if src.is_file():
            shutil.copy2(str(src), str(sup_dir / "{}_{}".format(tr, fn)))

    shutil.rmtree(str(tmp_plink), ignore_errors=True)
    print("[DONE] {} -> {} (fav_gt={})".format(cfg["folder"], out_dir, fav_gt))


TRACKS = [
    {
        "folder": "01_Panicle_Grain_Number_Pack", "short_id": "Panicle_Grain_Number",
        "title": "Panicle Grain Number (DSLS_BLUP & SSLS_BLUP)",
        "primary_trait": "DSLS_BLUP", "short_name": "Grains/Panicle", "unit": "count", "h2": "0.673", "fav_high": True,
        "fig1_traits": [("DSLS_BLUP", "Total Grains/Panicle (DSLS)", "grains"), ("SSLS_BLUP", "Filled Grains/Panicle (SSLS)", "grains")],
        "manhattan_bands": [(7, 28_290_297, True), (4, 31_360_884, True), (6, 3_537_268, False), (6, 4_049_566, False)],
        "manhattan_rows": [
            {"trait": "DSLS_BLUP", "label": "Total Grains / Panicle (DSLS_BLUP, 5 Env, H2=0.67)", "annots": [
                (6, 3_537_268, "QTL_Chr6_3.54Mb (Tier 1, LMM=8.85)\nOsRLCK200 / LOC_Os06g07300 / OsCML30", False, 0.045, 0.16),
                (6, 4_049_566, "QTL_Chr6_4.05Mb\nPPR stop_gained", False, 0.095, 0.04),
                (4, 31_360_884, "NAL1 (Tier 1)", True, -0.02, 0.14),
                (7, 28_290_297, "FZP (Tier 1, LMM=12.9)", True, -0.02, 0.10),
            ]},
            {"trait": "SSLS_BLUP", "label": "Filled Grains / Panicle (SSLS_BLUP, 6 Env, H2=0.71)", "annots": [
                (6, 3_515_403, "QTL_Chr6_3.52Mb (Replicated, 0 Known Genes!)", False, 0.05, 0.16),
                (4, 31_360_884, "NAL1 (Tier 1)", True, -0.02, 0.14),
                (7, 28_290_297, "FZP (Tier 1, LMM=16.2)", True, -0.02, 0.10),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3A_DeepDive_QTL_Chr6_3.54Mb_OsRLCK200", "trait": "DSLS_BLUP", "qtl_id": "QTL_Chr6_3.54Mb",
                "chr": 6, "lead_snp": "Chr6__3537268", "lead_note": "LD to Hd3a = 0.113 | 264 SNPs",
                "ld_note": "Independent of Hd3a (r2=0.11)",
                "primary_gid": "LOC_Os06g07230", "primary_sym": "OsRLCK200",
                "key_coding_snp": "Chr6__3463690", "key_coding_lbl": "Chr6__3463690 (p.Arg93Gln)",
                "gene_desc": "Receptor-like cytoplasmic kinase 200 (adjacent to LOC_Os06g07300 & OsCML30)",
                "qk_p": "0.0328 (OsCML30)",
                "forest_traits": [("DSLS_BLUP", "Total Grains\n(DSLS)"), ("SSLS_BLUP", "Filled Grains\n(SSLS)"), ("ECZG_BLUP", "Secondary\nBranches"), ("YCZG_BLUP", "Primary\nBranches")],
                "forest_snps": [("Chr6__3537268", "Lead Chr6__3537268", "#6A1B9A"), ("Chr6__3504133", "LOC_Os06g07300 (p.Leu26Arg)", "#1565C0"), ("Chr6__3463690", "OsRLCK200 (p.Arg93Gln)", "#00796B")],
            },
            {
                "fig3_name": "Fig3B_DeepDive_QTL_Chr6_4.05Mb_PPR_stop", "trait": "DSLS_BLUP", "qtl_id": "QTL_Chr6_4.05Mb",
                "chr": 6, "lead_snp": "Chr6__4049566", "lead_note": "LD to Hd3a = 0.057 | 120 SNPs",
                "ld_note": "Independent of Hd3a (r2=0.06)",
                "primary_gid": "LOC_Os06g08650", "primary_sym": "OsPPR_06g08650",
                "key_coding_snp": "Chr6__4313954", "key_coding_lbl": "Chr6__4313954 (p.Arg215*)",
                "gene_desc": "Mitochondrial PPR protein (natural HIGH stop_gained p.Arg215*, +39.1 grains/panicle)",
                "qk_p": "0.0016",
                "forest_traits": [("DSLS_BLUP", "Total Grains\n(DSLS)"), ("SSLS_BLUP", "Filled Grains\n(SSLS)"), ("ECZG_BLUP", "Secondary\nBranches"), ("YCZG_BLUP", "Primary\nBranches")],
                "forest_snps": [("Chr6__4049566", "Lead Chr6__4049566", "#6A1B9A"), ("Chr6__4313954", "PPR stop_gained (p.Arg215*)", "#C62828"), ("Chr6__4313957", "PPR missense (p.Gln216Lys)", "#1565C0")],
            },
        ],
        "extra_gids": ["LOC_Os06g07300", "LOC_Os06g07560", "LOC_Os06g08660"],
        "stack_loci": [("FZP", "Chr7__28290297"), ("Chr6:3.54Mb", "Chr6__3537268"), ("Chr6:4.05Mb", "Chr6__4049566")],
    },
    {
        "folder": "02_Grain_Width_Pack", "short_id": "Grain_Width_OsEXO70",
        "title": "Grain Width (LK_BLUP, 12 Environments, H2 = 0.937)",
        "primary_trait": "LK_BLUP", "short_name": "Grain Width", "unit": "mm", "h2": "0.937", "fav_high": True,
        "fig1_traits": [("LK_BLUP", "Grain Width (LK_BLUP)", "mm")],
        "manhattan_bands": [(5, 5_361_894, True), (8, 26_534_519, True), (1, 39_374_803, False)],
        "manhattan_rows": [
            {"trait": "LK_BLUP", "label": "Grain Width (LK_BLUP, 12 Env, H2=0.937)", "annots": [
                (1, 39_374_803, "QTL_Chr1_39.37Mb (Tier 1, LMM=7.55)\nOsEXO70 (LOC_Os01g67820)", False, 0.04, 0.16),
                (5, 5_361_894, "GW5 / qSW5 (Tier 1, LMM=30.3)", True, 0.04, 0.06),
                (8, 26_534_519, "qGW8 / OsSPL16 (Tier 1)", True, 0.02, 0.16),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3_DeepDive_QTL_Chr1_39.37Mb_OsEXO70", "trait": "LK_BLUP", "qtl_id": "QTL_Chr1_39.37Mb",
                "chr": 1, "lead_snp": "Chr1__39374803", "lead_note": "LD to sd1 = 0.012 | 112 SNPs",
                "ld_note": "Independent of sd1 (r2=0.012)", "local_model": "gemma_lmm",
                "primary_gid": "LOC_Os01g67820", "primary_sym": "OsEXO70",
                "key_coding_snp": "Chr1__39412350", "key_coding_lbl": "Chr1__39412350 (p.Lys356Thr)",
                "gene_desc": "Exocyst complex subunit EXO70 (Dims=3, PIP=1.0, +0.39 mm grain width)",
                "qk_p": "2.30e-05",
                "forest_traits": [("LK_BLUP", "Grain Width\n(LK)"), ("CKB_BLUP", "L/W Ratio\n(CKB)"), ("LH_BLUP", "Grain Thick\n(LH)"), ("QLZ_BLUP", "1000-Grain Wt\n(QLZ)")],
                "forest_snps": [("Chr1__39374803", "Lead Chr1__39374803", "#6A1B9A"), ("Chr1__39412350", "OsEXO70 (p.Lys356Thr)", "#1565C0")],
            },
        ],
        "extra_gids": ["LOC_Os01g67710"],
        "stack_loci": [("GW5", "Chr5__5361894"), ("qGW8", "Chr8__26534519"), ("OsEXO70", "Chr1__39412350")],
    },
    {
        "folder": "03_Plant_Height_Pack", "short_id": "Plant_Height_OsSTK1",
        "title": "Plant Height (ZG_BLUP, 11 Environments, H2 = 0.940)",
        "primary_trait": "ZG_BLUP", "short_name": "Plant Height", "unit": "cm", "h2": "0.940", "fav_high": False,
        "fig1_traits": [("ZG_BLUP", "Plant Height (ZG_BLUP)", "cm")],
        "manhattan_bands": [(1, 38_112_582, True), (1, 35_648_282, False)],
        "manhattan_rows": [
            {"trait": "ZG_BLUP", "label": "Plant Height (ZG_BLUP, 11 Env, H2=0.940)", "annots": [
                (1, 35_648_282, "QTL_Chr1_35.65Mb (Tier 1, LMM=7.79)\nOsSTK1 + LOC_Os01g61630 (LD to sd1=0.06)", False, 0.06, 0.16),
                (1, 38_112_582, "sd1 (Tier 1, LMM=9.62)", True, 0.04, 0.08),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3_DeepDive_QTL_Chr1_35.65Mb_OsSTK1", "trait": "ZG_BLUP", "qtl_id": "QTL_Chr1_35.65Mb",
                "chr": 1, "lead_snp": "Chr1__35648282", "lead_note": "2.7 Mb from sd1 (r2 = 0.064) | 66 SNPs",
                "ld_note": "Independent of sd1 (r2=0.064)", "local_model": "gemma_lmm",
                "primary_gid": "LOC_Os01g61620", "primary_sym": "OsSTK1",
                "key_coding_snp": "Chr1__35656562", "key_coding_lbl": "Chr1__35656562 (p.Gln531Arg)",
                "gene_desc": "Protein kinase OsSTK1 (MLM P=8.33e-8; adjacent 338 bp to LOC_Os01g61630)",
                "qk_p": "0.0012 (LOC_Os01g61630)",
                "forest_traits": [("ZG_BLUP", "Plant Height\n(ZG)"), ("SC_BLUP", "Panicle Length\n(SC)"), ("JYCD_BLUP", "Flag Leaf Len\n(JYCD)")],
                "forest_snps": [("Chr1__35648282", "Lead Chr1__35648282", "#6A1B9A"), ("Chr1__35656562", "OsSTK1 (p.Gln531Arg)", "#1565C0"), ("Chr1__35659853", "LOC_Os01g61630 (p.Ala354Thr)", "#00796B")],
            },
        ],
        "extra_gids": ["LOC_Os01g61630"],
        "stack_loci": [("sd1", "Chr1__38112582"), ("OsSTK1", "Chr1__35656562")],
    },
    {
        "folder": "04_Heading_Date_Pack", "short_id": "Heading_Date_OsFBL1",
        "title": "Heading Date (CSQ_field_lowmidlat_BLUP, 14 Field Env, H2 = 0.911)",
        "primary_trait": "CSQ_field_lowmidlat_BLUP", "short_name": "Heading Date", "unit": "days", "h2": "0.911", "fav_high": False,
        "fig1_traits": [("CSQ_field_lowmidlat_BLUP", "Heading Date (14 Field Env)", "days")],
        "manhattan_bands": [(7, 8_857_359, True), (1, 23_280_225, False)],
        "manhattan_rows": [
            {"trait": "CSQ_field_lowmidlat_BLUP", "label": "Heading Date (CSQ_field_lowmidlat_BLUP, 14 Env, H2=0.911)", "annots": [
                (1, 23_280_225, "QTL_Chr1_23.28Mb (Pure-Novel Tier 1, LMM=8.54)\nOsFBL1 (LOC_Os01g41340)", False, 0.05, 0.14),
                (7, 8_857_359, "Ghd7 (Tier 1, LMM=9.35)", True, 0.03, 0.10),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3_DeepDive_QTL_Chr1_23.28Mb_OsFBL1", "trait": "CSQ_field_lowmidlat_BLUP", "qtl_id": "QTL_Chr1_23.28Mb",
                "chr": 1, "lead_snp": "Chr1__23280225", "lead_note": "Pure-Novel (0 known genes) | 178 SNPs",
                "ld_note": "0 Known Genes | LD to sd1 = 0.005",
                "primary_gid": "LOC_Os01g41340", "primary_sym": "OsFBL1",
                "key_coding_snp": "Chr1__23393379", "key_coding_lbl": "Chr1__23393379 (p.Gln362Lys)",
                "gene_desc": "F-box + LRR protein OsFBL1 (PIP=1.0, MLM P=2.63e-6; uncloned for heading date)",
                "qk_p": "MLM 2.63e-06",
                "forest_traits": [("CSQ_field_lowmidlat_BLUP", "Heading Date\n(Low/Mid-Lat)"), ("CSQ_field_all_BLUP", "Heading Date\n(All 17 Env)"), ("CSQ_YD_YG_BLUP", "Heading Date\n(Photoperiod)")],
                "forest_snps": [("Chr1__23280225", "Lead Chr1__23280225", "#6A1B9A"), ("Chr1__23393379", "OsFBL1 (p.Gln362Lys)", "#1565C0"), ("Chr1__23441105", "LOC_Os01g41400 (p.Ala347Val)", "#00796B")],
            },
        ],
        "extra_gids": ["LOC_Os01g41400"],
        "stack_loci": [("Ghd7", "Chr7__8857359"), ("Chr1:23.28Mb", "Chr1__23280225")],
    },
    {
        "folder": "05_Stigma_Length_Pack", "short_id": "Stigma_Length_LTPL117",
        "title": "Hybrid Rice Stigma Length (ZTCD_zBLUP, 4 Env, H2 = 0.741)",
        "primary_trait": "ZTCD_zBLUP", "short_name": "Stigma Length", "unit": "Z-score", "h2": "0.741", "fav_high": True,
        "fig1_traits": [("ZTCD_zBLUP", "Stigma Length (ZTCD_zBLUP)", "Z-score")],
        "manhattan_bands": [(3, 16_733_441, True), (3, 7_939_629, False)],
        "manhattan_rows": [
            {"trait": "ZTCD_zBLUP", "label": "Stigma Length (ZTCD_zBLUP, 4 Env, H2=0.741)", "annots": [
                (3, 7_939_629, "QTL_Chr3_7.94Mb (Pure-Novel Tier 1, LMM=7.14)\nLTPL117 (LOC_Os03g14615)", False, -0.02, 0.16),
                (3, 16_733_441, "GS3 (Tier 1, LMM=17.7)", True, 0.04, 0.08),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3_DeepDive_QTL_Chr3_7.94Mb_LTPL117", "trait": "ZTCD_zBLUP", "qtl_id": "QTL_Chr3_7.94Mb",
                "chr": 3, "lead_snp": "Chr3__7939629", "lead_note": "Pure-Novel (0 known genes) | 104 SNPs",
                "ld_note": "0 Known Genes | 8.8 Mb from GS3", "local_model": "gemma_lmm",
                "primary_gid": "LOC_Os03g14615", "primary_sym": "LTPL117",
                "key_coding_snp": "Chr3__7940066", "key_coding_lbl": "Chr3__7940066 (p.Thr28Pro)",
                "gene_desc": "Lipid transfer protein LTPL117 (1.29 kb short gene, Dims=3, PIP=1.0, MAGMA=2.39e-6)",
                "qk_p": "MLM 1.24e-06",
                "forest_traits": [("ZTCD_zBLUP", "Stigma Length\n(ZTCD)"), ("LC_BLUP", "Grain Length\n(LC)"), ("CKB_BLUP", "L/W Ratio\n(CKB)")],
                "forest_snps": [("Chr3__7939629", "Lead Chr3__7939629", "#6A1B9A"), ("Chr3__7940066", "LTPL117 (p.Thr28Pro)", "#1565C0")],
            },
        ],
        "extra_gids": ["LOC_Os03g14610"],
        "stack_loci": [("GS3", "Chr3__16733441"), ("LTPL117", "Chr3__7940066")],
    },
    {
        "folder": "06_Flag_Leaf_Angle_Pack", "short_id": "Flag_Leaf_Angle",
        "title": "Ideal Plant Architecture — Flag Leaf Angle (JYJD_BLUP, 4 Env, H2 = 0.581)",
        "primary_trait": "JYJD_BLUP", "short_name": "Flag Leaf Angle", "unit": "deg", "h2": "0.581", "fav_high": False,
        "fig1_traits": [("JYJD_BLUP", "Flag Leaf Angle (JYJD_BLUP)", "deg")],
        "manhattan_bands": [(8, 8_666_890, False), (7, 26_561_471, False), (3, 7_644_271, False)],
        "manhattan_rows": [
            {"trait": "JYJD_BLUP", "label": "Flag Leaf Angle (JYJD_BLUP, 4 Env, H2=0.581)", "annots": [
                (3, 7_644_271, "QTL_Chr3_7.64Mb (Tier 1, LMM=7.14)\nOsAUX3 (p.Phe353Cys, delta=23.7 deg)", False, 0.02, 0.16),
                (7, 26_561_471, "QTL_Chr7_26.56Mb (LMM=7.50)\nOs1-CysPrxB / Peroxidase", False, -0.02, 0.17),
                (8, 8_666_890, "QTL_Chr8_8.67Mb (Pure-Novel, LMM=7.48)\nLOC_Os08g14390", False, 0.05, 0.12),
            ]},
        ],
        "deep_loci": [
            {
                "fig3_name": "Fig3A_DeepDive_QTL_Chr8_8.67Mb_PureNovel", "trait": "JYJD_BLUP", "qtl_id": "QTL_Chr8_8.67Mb",
                "chr": 8, "lead_snp": "Chr8__8666890", "lead_note": "Pure-Novel (0 known genes) | 25 SNPs",
                "ld_note": "0 Known Genes | LD to qGW8 = 0.001", "local_model": "gemma_lmm",
                "primary_gid": "LOC_Os08g14390", "primary_sym": "LOC_Os08g14390",
                "key_coding_snp": "Chr8__8635998", "key_coding_lbl": "Chr8__8635998 (p.Val257Ile)",
                "gene_desc": "Pure-novel Chr8 locus (MLM P=2.07e-7; 15 coding variants)",
                "qk_p": "MLM 2.07e-07",
                "forest_traits": [("JYJD_BLUP", "Flag Leaf Angle\n(JYJD)"), ("JYKD_BLUP", "Flag Leaf Width\n(JYKD)"), ("JYCD_BLUP", "Flag Leaf Len\n(JYCD)"), ("ZG_BLUP", "Plant Height\n(ZG)")],
                "forest_snps": [("Chr8__8666890", "Lead Chr8__8666890", "#6A1B9A"), ("Chr8__8635998", "LOC_Os08g14390 (p.Val257Ile)", "#1565C0")],
            },
            {
                "fig3_name": "Fig3B_DeepDive_QTL_Chr3_7.64Mb_OsAUX3", "trait": "JYJD_BLUP", "qtl_id": "QTL_Chr3_7.64Mb",
                "chr": 3, "lead_snp": "Chr3__7644271", "lead_note": "94 SNPs | 4/4 LMM",
                "ld_note": "Auxin Influx Carrier OsAUX3 (New Leaf-Angle Function!)", "local_model": "gemma_lmm",
                "primary_gid": "LOC_Os03g14080", "primary_sym": "OsAUX3",
                "key_coding_snp": "Chr3__7648971", "key_coding_lbl": "Chr3__7648971 (p.Phe353Cys)",
                "gene_desc": "Auxin influx carrier OsAUX3 (Dims=3, PIP=1.0, 23.7 deg flag leaf angle shift!)",
                "qk_p": "0.0109",
                "forest_traits": [("JYJD_BLUP", "Flag Leaf Angle\n(JYJD)"), ("JYKD_BLUP", "Flag Leaf Width\n(JYKD)"), ("LC_BLUP", "Grain Length\n(LC)"), ("ZTCD_zBLUP", "Stigma Length\n(ZTCD)")],
                "forest_snps": [("Chr3__7644271", "Lead Chr3__7644271", "#6A1B9A"), ("Chr3__7648971", "OsAUX3 (p.Phe353Cys)", "#00796B")],
            },
        ],
        "extra_gids": ["LOC_Os07g44440", "LOC_Os07g44480"],
        "stack_loci": [("Chr8:8.67Mb", "Chr8__8666890"), ("OsAUX3", "Chr3__7648971"), ("Chr7:26.56Mb", "Chr7__26561471")],
    },
]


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
    base_out = pipe / "output/Stage13_Publication_Synthesis" / tag / "09_Tier1_Standalone_Paper_Packs"
    base_out.mkdir(parents=True, exist_ok=True)

    phe_df = pd.read_csv(pipe / "output/Stage02_Phenotype/traits.clean.tsv", sep="\t")
    meta_df = pd.read_csv(args.sample_meta, sep="\t")
    master_qtls = list(csv.DictReader((pipe / "output/ALL40_Master_QTL_Summary.{}.tsv".format(tag)).open(encoding="utf-8"), delimiter="\t"))
    tier12_qtls = [q for q in master_qtls if q.get("Evidence_Tier") in ("Tier 1", "Tier 2")]
    bfile = pipe / "output/Stage01_GenotypeQC/rice946.final_clean"

    for cfg in TRACKS:
        build_track_pack(cfg, pipe, tag, args.plink_bin, bfile, args.gff3, phe_df, meta_df, tier12_qtls, base_out)
    print("ALL 6 STANDALONE TIER 1 PAPER PACKS COMPLETED!")


if __name__ == "__main__":
    main()
