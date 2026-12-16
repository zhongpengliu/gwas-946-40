#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stage 13 Part 1: Publication-Grade Annotated Manhattan Plots (40 traits + Top-12 showcase grid),
Phenome-wide shared QTL regions and descriptive anchor SNP effect directions.

Outputs under: <pipeline_dir>/output/Stage13_Publication_Synthesis/<tag>/
  - 01_Annotated_Manhattan/
  - 02_Phenome_Pleiotropy_Map/
"""

import argparse
from copy import copy
import csv
import json
import math
import os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.linewidth"] = 0.9


# MSU7 rice chromosome lengths (bp)
CHR_LEN = {
    1: 43270923, 2: 35937250, 3: 36413819, 4: 35502694,
    5: 29958434, 6: 31248787, 7: 29697621, 8: 28443022,
    9: 23012720, 10: 23207287, 11: 29021106, 12: 27531856,
}

# Build cumulative offsets with small inter-chromosome gap
CHR_GAP = 3_500_000
CHR_OFFSET = {}
CHR_CENTER = {}
_cur = 0
for _c in range(1, 13):
    CHR_OFFSET[_c] = _cur
    CHR_CENTER[_c] = _cur + CHR_LEN[_c] / 2.0
    _cur += CHR_LEN[_c] + CHR_GAP
TOTAL_GENOME_SPAN = _cur - CHR_GAP


def short_symbol(raw):
    if not raw or raw == "-":
        return ""
    s = str(raw).split("|")[0].split(";")[0].strip()
    if len(s) > 16:
        s = s[:15] + "."
    return s


def parse_float(v):
    try:
        x = float(v)
        return None if (math.isnan(x) or math.isinf(x)) else x
    except Exception:
        return None


def place_labels_greedy(annotations, x_span, y_max):
    """
    annotations: list of dict(x, y, label, kind)
    Returns list of dict with added tx, ty (text positions) avoiding collisions.
    """
    if not annotations:
        return []
    # Sort left to right
    items = sorted(annotations, key=lambda d: (d["x"], -d["y"]))
    placed = []
    min_dx = x_span * 0.068
    min_dy = y_max * 0.068
    y_floor = y_max * 0.12
    y_ceil = y_max * 1.18

    for it in items:
        tx = it["x"]
        ty = min(y_ceil, max(it["y"] + y_max * 0.06, y_floor))
        # Try candidate offsets (small vertical / horizontal shifts)
        best_pos = (tx, ty)
        for attempt in range(36):
            dy_step = (attempt // 3) * (y_max * 0.058)
            dx_dir = [0, 1, -1][attempt % 3]
            cand_x = max(x_span * 0.02, min(x_span * 0.96, tx + dx_dir * x_span * 0.022 * ((attempt // 6) + 1)))
            cand_y = min(y_ceil, ty + dy_step)
            conflict = False
            for px, py in placed:
                if abs(cand_x - px) < min_dx and abs(cand_y - py) < min_dy:
                    conflict = True
                    break
            if not conflict:
                best_pos = (cand_x, cand_y)
                break
        placed.append(best_pos)
        out = dict(it)
        out["tx"], out["ty"] = best_pos
        items[items.index(it)] = out
    return items


def render_one_manhattan(task):
    """Worker function to render one trait's annotated Manhattan plot (PNG + PDF)."""
    trait, gwas_path, out_png, out_pdf, bonf_p, peff_p, known_annots, novel_annots, meta_str = task
    if not os.path.isfile(gwas_path):
        return (trait, "MISSING_GWAS")

    df = pd.read_csv(
        gwas_path,
        sep="\t",
        usecols=["CHR", "BP", "P"],
        dtype={"CHR": np.int16, "BP": np.int64, "P": np.float64},
    )
    df = df.dropna()
    df = df[(df["CHR"] >= 1) & (df["CHR"] <= 12) & (df["P"] > 0) & (df["P"] <= 1)]
    if df.empty:
        return (trait, "EMPTY_GWAS")
    df["neglogp"] = -np.log10(np.maximum(df["P"].to_numpy(), 1e-300))
    df["cumpos"] = df["CHR"].map(CHR_OFFSET).to_numpy() + df["BP"].to_numpy()

    # Keep 100% of SNPs with P <= 1e-2, uniformly thin background P > 1e-2 to ~60k points
    sig_mask = df["P"] <= 1e-2
    df_sig = df[sig_mask]
    df_bg = df[~sig_mask]
    if len(df_bg) > 60000:
        step = max(1, len(df_bg) // 60000)
        df_bg = df_bg.iloc[::step]
    df_plot = pd.concat([df_bg, df_sig], ignore_index=True)

    bonf_y = -math.log10(bonf_p)
    peff_y = -math.log10(peff_p)
    raw_ymax = float(df_plot["neglogp"].max()) if len(df_plot) else 10.0
    # Cap display at 85 if ultra-extreme p-values exist, or keep natural scale up to 120
    cap_y = 120.0
    capped = raw_ymax > cap_y
    if capped:
        df_plot["neglogp_plot"] = np.minimum(df_plot["neglogp"], cap_y)
        y_top = cap_y
    else:
        df_plot["neglogp_plot"] = df_plot["neglogp"]
        y_top = max(raw_ymax, bonf_y + 2.0)

    # Match exact peak y inside each annotated gene's QTL window for accurate star placement
    ann_pts = []
    # Known genes (red stars, up to 8 non-overlapping peaks)
    used_bins = set()
    for ka in known_annots:
        c = ka["chr"]
        q_st, q_en = ka["q_start"], ka["q_end"]
        sub = df_sig[(df_sig["CHR"] == c) & (df_sig["BP"] >= q_st) & (df_sig["BP"] <= q_en)]
        if len(sub) > 0:
            idx_max = sub["neglogp"].idxmax()
            px = float(sub.loc[idx_max, "cumpos"])
            py = min(cap_y, float(sub.loc[idx_max, "neglogp"]))
        else:
            # Never place a marker using a different model's minimum P.
            continue
        bin_key = (c, int(px // 1_800_000))
        if bin_key in used_bins:
            continue
        used_bins.add(bin_key)
        ann_pts.append({
            "x": px, "y": py, "label": ka["label"], "kind": "known",
            "matched": ka["matched"],
        })
        if len(ann_pts) >= 8:
            break

    # Novel TierA genes (blue diamonds, up to 5)
    n_novel = 0
    for na in novel_annots:
        c = na["chr"]
        g_mid = (na["g_start"] + na["g_end"]) // 2
        sub = df_sig[(df_sig["CHR"] == c) & (df_sig["BP"] >= g_mid - 150000) & (df_sig["BP"] <= g_mid + 150000)]
        if len(sub) > 0:
            idx_max = sub["neglogp"].idxmax()
            px = float(sub.loc[idx_max, "cumpos"])
            py = min(cap_y, float(sub.loc[idx_max, "neglogp"]))
        else:
            # Never place a marker using a different model's minimum P.
            continue
        bin_key = (c, int(px // 1_500_000))
        if bin_key in used_bins:
            continue
        used_bins.add(bin_key)
        ann_pts.append({
            "x": px, "y": py, "label": na["label"], "kind": "novel",
            "pure": na["pure"],
        })
        n_novel += 1
        if n_novel >= 5:
            break

    placed = place_labels_greedy(ann_pts, TOTAL_GENOME_SPAN, y_top)

    fig, ax = plt.subplots(figsize=(13.5, 4.6), dpi=300)
    colors = {1: "#2B5C8F", 0: "#85A3C2"}
    for c in range(1, 13):
        sub = df_plot[df_plot["CHR"] == c]
        ax.scatter(
            sub["cumpos"], sub["neglogp_plot"],
            s=4.5, c=colors[c % 2], alpha=0.82, edgecolors="none", rasterized=True
        )

    # Highlight Bonf-significant SNPs
    sub_bonf = df_plot[df_plot["P"] <= bonf_p]
    if len(sub_bonf) > 0:
        ax.scatter(
            sub_bonf["cumpos"], sub_bonf["neglogp_plot"],
            s=10, c="#D95F02", alpha=0.88, edgecolors="none", zorder=3, rasterized=True
        )

    ax.axhline(bonf_y, color="#C0392B", linestyle="--", linewidth=1.0, label="Bonferroni (P = {:.2e})".format(bonf_p))
    ax.axhline(peff_y, color="#7F8C8D", linestyle=":", linewidth=0.9, label="M_eff (P = {:.2e})".format(peff_p))

    # Plot gene annotations
    for pt in placed:
        if pt["kind"] == "known":
            col = "#B71C1C" if pt.get("matched") else "#C62828"
            ax.scatter([pt["x"]], [pt["y"]], s=68, marker="*", color=col, edgecolor="white", linewidth=0.4, zorder=6)
            ax.annotate(
                pt["label"],
                xy=(pt["x"], pt["y"]),
                xytext=(pt["tx"], pt["ty"]),
                fontsize=8.2,
                fontstyle="italic",
                fontweight="bold",
                color=col,
                ha="center",
                va="bottom",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#FFF5F5", edgecolor=col, linewidth=0.6, alpha=0.92),
                arrowprops=dict(arrowstyle="-", color=col, linewidth=0.7, shrinkA=0, shrinkB=2),
                zorder=7,
            )
        else:
            col = "#0D47A1"
            ax.scatter([pt["x"]], [pt["y"]], s=38, marker="D", color=col, edgecolor="white", linewidth=0.4, zorder=6)
            ax.annotate(
                pt["label"],
                xy=(pt["x"], pt["y"]),
                xytext=(pt["tx"], pt["ty"]),
                fontsize=7.6,
                fontweight="bold",
                color=col,
                ha="center",
                va="bottom",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#EEF6FF", edgecolor=col, linewidth=0.6, alpha=0.92),
                arrowprops=dict(arrowstyle="-", color=col, linewidth=0.7, shrinkA=0, shrinkB=2),
                zorder=7,
            )

    y_lim_top = max(y_top * 1.26, bonf_y * 1.35)
    if placed:
        y_lim_top = max(y_lim_top, max(pt["ty"] for pt in placed) + y_top * 0.14)

    ax.set_xlim(-CHR_GAP * 0.5, TOTAL_GENOME_SPAN + CHR_GAP * 0.5)
    ax.set_ylim(0, y_lim_top)
    ax.set_xticks([CHR_CENTER[c] for c in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(c) for c in range(1, 13)], fontsize=9.5)
    ax.set_ylabel(r"$-\log_{10}(P)$" + (" (capped at 120)" if capped else ""), fontsize=10.5)
    ax.set_xlabel("Rice MSU7 Chromosomes", fontsize=10.5)
    ax.set_title("{} — Annotated GWAS Manhattan (rMVP MLM)  |  {}".format(trait, meta_str), fontsize=11.5, fontweight="bold", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35)

    handles = [
        plt.Line2D([0], [0], color="#C0392B", lw=1.0, ls="--", label=f"Bonferroni ({bonf_p:.2e})"),
        plt.Line2D([0], [0], color="#7F8C8D", lw=0.9, ls=":", label=f"M_eff ({peff_p:.2e})"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B71C1C", markersize=10, label="Known Rice Gene (Tier1/2)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0D47A1", markersize=6.5, label="Tier A Candidate (unmatched)"),
    ]
    ax.legend(handles=handles, loc="upper right", frameon=True, facecolor="white", framealpha=0.88, fontsize=8.0, ncol=2)

    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    return (trait, "OK(known={},novel={})".format(sum(1 for p in placed if p["kind"] == "known"), sum(1 for p in placed if p["kind"] == "novel")))


def build_top12_grid(out_dir_m1, top12_traits):
    """Compose a 4x3 showcase grid from the already-rendered high-res PNGs of top 12 flagship traits."""
    import matplotlib.image as mpimg
    fig, axes = plt.subplots(4, 3, figsize=(21, 12.5), dpi=220)
    for idx, t in enumerate(top12_traits[:12]):
        ax = axes[idx // 3, idx % 3]
        img_path = out_dir_m1 / "{}_annotated_manhattan.png".format(t)
        if img_path.is_file():
            img = mpimg.imread(str(img_path))
            ax.imshow(img)
        ax.axis("off")
    fig.suptitle("Rice946 GWAS Showcase — 12 Flagship Agronomic Traits (Known Genes & Unmatched Tier A Candidates)",
                 fontsize=15, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    fig.savefig(str(out_dir_m1 / "Summary_Top12_KeyTraits_Manhattan_Grid.png"), dpi=220)
    fig.savefig(str(out_dir_m1 / "Summary_Top12_KeyTraits_Manhattan_Grid.pdf"))
    plt.close(fig)


def build_all40_grid(out_dir_m1, all_traits):
    """Compose all 40 traits into a single high-resolution 10x4 poster PDF & PNG."""
    import matplotlib.image as mpimg
    nrows, ncols = 10, 4
    fig, axes = plt.subplots(nrows, ncols, figsize=(40, 36), dpi=200)
    for idx, t in enumerate(all_traits[:40]):
        ax = axes[idx // ncols, idx % ncols]
        img_path = out_dir_m1 / "{}_annotated_manhattan.png".format(t)
        if img_path.is_file():
            ax.imshow(mpimg.imread(str(img_path)))
        ax.axis("off")
    for idx in range(len(all_traits), nrows * ncols):
        axes[idx // ncols, idx % ncols].axis("off")
    fig.suptitle(
        "Rice946 GWAS — All 40 Curated Traits Annotated Manhattan Plots (Red: Known Rice Genes | Blue: Unmatched Tier A Candidates)",
        fontsize=24, fontweight="bold", y=0.996
    )
    plt.subplots_adjust(left=0.005, right=0.995, bottom=0.005, top=0.985, wspace=0.02, hspace=0.04)
    fig.savefig(str(out_dir_m1 / "Summary_All40_Traits_Manhattan_Grid.pdf"), dpi=200)
    fig.savefig(str(out_dir_m1 / "Summary_All40_Traits_Manhattan_Grid.png"), dpi=180)
    plt.close(fig)


def build_phenome_pleiotropy_landscape(tier12_qtls, hotspots, overview_rows, out_dir_m2):
    """Module 2: Phenome-wide 40-Trait x 12-Chr QTL Landscape with hotspot & gene callouts."""
    # Group traits by biological category (English clean category labels for PDF compatibility)
    cat_en_map = {
        "抽穗期": "Heading Date",
        "粒型": "Grain Shape & Weight",
        "粒重": "Grain Shape & Weight",
        "米质": "Grain Shape & Weight",
        "芒": "Panicle & Tiller",
        "株型": "Plant & Leaf Arch.",
        "叶型": "Plant & Leaf Arch.",
        "穗部": "Panicle & Tiller",
        "分蘖": "Panicle & Tiller",
        "花器": "Floral Organ",
        "白叶枯": "Bacterial Blight",
        "抗病": "Bacterial Blight",
        "耐冷": "Cold & Seedling",
        "冷": "Cold & Seedling",
        "根": "Cold & Seedling",
        "叶绿素": "Cold & Seedling",
        "生理": "Cold & Seedling",
    }
    cat_order = [
        "Heading Date", "Grain Shape & Weight", "Plant & Leaf Arch.",
        "Panicle & Tiller", "Floral Organ", "Bacterial Blight", "Cold & Seedling"
    ]
    trait_cat = {}
    for r in overview_rows:
        t = r["Trait"]
        raw_cat = r.get("生物学分类", "")
        c_en = "Cold & Seedling" if t.startswith(("NL", "HNL", "NDL")) else ("Panicle & Tiller" if t == "MWB_BLUP" else "Other")
        for k, v in cat_en_map.items():
            if k in raw_cat:
                c_en = v
                break
        trait_cat[t] = c_en

    ordered_traits = sorted(
        [r["Trait"] for r in overview_rows],
        key=lambda t: (cat_order.index(trait_cat[t]) if trait_cat[t] in cat_order else 99, t)
    )
    trait_y = {t: i for i, t in enumerate(ordered_traits)}

    fig, ax = plt.subplots(figsize=(16.5, 11.5), dpi=300)

    # Alternate chromosome background bands
    for c in range(1, 13):
        if c % 2 == 1:
            ax.axvspan(CHR_OFFSET[c], CHR_OFFSET[c] + CHR_LEN[c], color="#F4F6F9", zorder=0)

    # Category horizontal separator bands
    cat_palette = {
        "Heading Date": "#E8F5E9",
        "Grain Shape & Weight": "#FFF8E1",
        "Plant & Leaf Arch.": "#E3F2FD",
        "Panicle & Tiller": "#FCE4EC",
        "Floral Organ": "#F3E5F5",
        "Bacterial Blight": "#FFEBEE",
        "Cold & Seedling": "#ECEFF1",
    }
    prev_cat = None
    cat_spans = []
    for i, t in enumerate(ordered_traits):
        c_en = trait_cat[t]
        if c_en != prev_cat:
            cat_spans.append([c_en, i, i])
            prev_cat = c_en
        else:
            cat_spans[-1][2] = i
    for c_en, y0, y1 in cat_spans:
        if y0 > 0:
            ax.axhline(y0 - 0.5, color="#B0BEC5", linestyle="-", linewidth=0.7, zorder=1)
        ax.text(
            TOTAL_GENOME_SPAN + CHR_GAP * 0.7, (y0 + y1) / 2.0,
            c_en, va="center", ha="left", fontsize=8.8, fontweight="bold", color="#37474F"
        )

    # Highlight up to 14 shared regions (N_Traits >= 4) with vertical shaded ribbons + top labels
    top_hs = [h for h in hotspots if int(h["N_Traits"]) >= 4][:14]
    hs_labels = []
    for h in top_hs:
        c = int(h["CHR"])
        x0 = CHR_OFFSET[c] + int(h["Start"])
        x1 = CHR_OFFSET[c] + int(h["End"])
        xm = (x0 + x1) / 2.0
        ax.axvspan(x0, x1, color="#FFE082", alpha=0.32, zorder=1)
        # Pick crisp label for hotspot
        kstr = h.get("Known_Genes_In_Hotspot", "-")
        lbl = ""
        for star in ("Ghd7", "FZP", "NAL1", "GSE5", "GW5", "qGW8", "sd1", "GS3", "FC1", "OsSMAX1", "OsPHR2", "OsAO3", "OsCPK18"):
            if star in kstr:
                lbl = star
                break
        if not lbl:
            if kstr and kstr != "-":
                lbl = kstr.split("(")[0].split(";")[0].strip()
            else:
                lbl = "Unmatched_Chr{}_{:.1f}Mb".format(c, (int(h["Start"]) + int(h["End"])) / 2e6)
        hs_labels.append({"x": xm, "y": len(ordered_traits) - 0.3, "label": "{} ({})".format(lbl, h["N_Traits"])})

    # Plot all Tier 1 & Tier 2 QTL bubbles
    for q in tier12_qtls:
        t = q["Trait"]
        if t not in trait_y:
            continue
        c = int(q["CHR"])
        bp = int(q["Rep_BP"])
        x = CHR_OFFSET[c] + bp
        y = trait_y[t]
        mp = parse_float(q["Min_P"])
        nlp = min(60.0, -math.log10(max(mp, 1e-300))) if mp is not None else 0.0
        sz = 22.0 + nlp * 3.8
        is_t1 = q["Evidence_Tier"] == "Tier 1"
        ax.scatter(
            [x], [y], s=sz,
            color="#C0392B" if is_t1 else "#E67E22",
            alpha=0.88 if is_t1 else 0.72,
            edgecolor="white", linewidth=0.5, zorder=4 if is_t1 else 3
        )

    # Spread hotspot labels evenly across top with angled leader lines so dense Chr7 hotspots NEVER overlap
    hs_labels.sort(key=lambda d: d["x"])
    n_hl = len(hs_labels)
    if n_hl > 0:
        # Iteratively push adjacent labels apart horizontally along 2 clean rows
        min_gap_x = TOTAL_GENOME_SPAN * 0.088
        row_pts = [[], []]
        for idx_h, hl in enumerate(hs_labels):
            row_i = idx_h % 2
            tx = hl["x"]
            if row_pts[row_i] and tx - row_pts[row_i][-1] < min_gap_x:
                tx = row_pts[row_i][-1] + min_gap_x
            tx = min(TOTAL_GENOME_SPAN * 0.98, tx)
            row_pts[row_i].append(tx)
            ty = len(ordered_traits) + 0.55 + row_i * 1.85
            is_nov = hl["label"].startswith("Unmatched")
            col = "#7B1FA2" if is_nov else "#B71C1C"
            ax.annotate(
                hl["label"],
                xy=(hl["x"], len(ordered_traits) - 0.5),
                xytext=(tx, ty),
                fontsize=8.0,
                fontweight="bold",
                fontstyle="normal" if is_nov else "italic",
                color=col,
                ha="center",
                va="bottom",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=col, lw=0.55, alpha=0.92),
                arrowprops=dict(arrowstyle="-", color="#78909C", lw=0.65),
            )

    ax.set_xlim(-CHR_GAP * 0.5, TOTAL_GENOME_SPAN + CHR_GAP * 0.5)
    ax.set_ylim(-0.8, len(ordered_traits) + 4.4)
    ax.set_yticks(range(len(ordered_traits)))
    ax.set_yticklabels(ordered_traits, fontsize=8.0)
    ax.set_xticks([CHR_CENTER[c] for c in range(1, 13)])
    ax.set_xticklabels(["Chr{}".format(c) for c in range(1, 13)], fontsize=10, fontweight="bold")
    ax.set_xlabel("Rice MSU7 Genome Coordinates", fontsize=11, fontweight="bold")
    ax.set_title(f"Phenome-Wide QTL Landscape & Shared Regions ({len(ordered_traits)} trait definitions)",
                 fontsize=13, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    n1 = sum(q["Evidence_Tier"] == "Tier 1" for q in tier12_qtls)
    leg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#C0392B", markersize=9, label=f"Tier 1 QTL (n={n1})"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#E67E22", markersize=8, label=f"Tier 2 QTL (n={len(tier12_qtls) - n1})"),
        mpatches.Patch(color="#FFE082", alpha=0.5, label="Shared Region (>=4 trait definitions)"),
    ]
    ax.legend(handles=leg_handles, loc="lower right", frameon=True, facecolor="white", fontsize=8.8)

    plt.tight_layout(rect=[0, 0, 0.90, 1])
    fig.savefig(str(out_dir_m2 / "Fig_Phenome_Pleiotropy_Landscape.png"), dpi=300)
    fig.savefig(str(out_dir_m2 / "Fig_Phenome_Pleiotropy_Landscape.pdf"))
    plt.close(fig)


def read_anchor_references(pipe, snps):
    """Use the final panel's allele coding. Ambiguous IDs have no reference."""
    refs = {}
    paths = list((pipe / "output" / "Stage01_GenotypeQC").glob("*.final_clean.bim"))
    if not snps or len(paths) != 1:
        return refs
    with paths[0].open(encoding="utf-8") as fh:
        for line in fh:
            fields = line.split()
            if len(fields) < 6 or fields[1] not in snps:
                continue
            chrom, sid, _, bp, a1, a2 = fields[:6]
            pair = (a1.upper(), a2.upper())
            if sid in refs or pair[0] == pair[1] or not set(pair) <= set("ACGT"):
                refs[sid] = None
            else:
                refs[sid] = (chrom.lower().replace("chr", "", 1), bp, pair)
    return refs


def harmonize_effect(row, ref):
    """Return (status, (beta, SE, P, Z)) oriented to BIM A1 on the same panel strand."""
    if ref is None:
        return "INVALID_BIM_REFERENCE", None
    chrom, bp, pair = ref
    if row["CHR"] != chrom or row["BP"] != bp:
        return "COORDINATE_MISMATCH", None
    alleles = (row["A1"].upper(), row["A2"].upper())
    if alleles not in (pair, pair[::-1]):
        return "ALLELE_MISMATCH", None
    beta, se, p = (parse_float(row[k]) for k in ("BETA", "SE", "P"))
    if beta is None or se is None or se <= 0 or p is None or not 0 <= p <= 1:
        return "INVALID_STATISTIC", None
    if alleles != pair:
        beta = -beta
    if not math.isfinite(beta / se):
        return "INVALID_STATISTIC", None
    return ("ALIGNED" if alleles == pair else "FLIPPED"), (beta, se, p, beta / se)


def read_anchor_effects(pipe, needed, refs):
    results = {}
    for t, snps in needed.items():
        path = pipe / "output" / "Stage04_SingleLocus_LMM" / "std" / f"rmvp_mlm.{t}.gwas.tsv"
        if not path.is_file():
            continue
        with path.open(encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if not {"SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"}.issubset(header):
                for sid in snps:
                    results[t, sid] = ("INVALID_HEADER", None)
                continue
            idx_snp = header.index("SNP")
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) <= idx_snp or fields[idx_snp] not in snps:
                    continue
                sid = fields[idx_snp]
                if (t, sid) in results:
                    results[t, sid] = ("DUPLICATE_SNP", None)
                elif len(fields) != len(header):
                    results[t, sid] = ("INVALID_ROW", None)
                else:
                    results[t, sid] = harmonize_effect(dict(zip(header, fields)), refs.get(sid))
    return results


def summarize_anchor(h, traits, sid, ref, effects, n_tests):
    # The denominator includes missing tests. Discovery and this screen share the panel.
    cutoff = 0.05 / max(1, n_tests)
    positive, negative, details = [], [], []
    n_valid = 0
    for t in traits:
        status, stats = effects.get((t, sid), ("MISSING", None))
        if ref is None:
            status, stats = ("NO_ANCHOR" if not sid else "INVALID_BIM_REFERENCE"), None
        if stats is None:
            details.append(f"{t}:{status}")
            continue
        b, se, p, z = stats
        n_valid += 1
        supported = p <= cutoff and b != 0
        if supported:
            (positive if b > 0 else negative).append(f"{t}({b:+.5g})")
        details.append(f"{t}:{status},BETA={b:+.6g},SE={se:.6g},Z={z:+.3g},P={p:.6g},"
                       f"P_Bonf={min(1.0, p * n_tests):.6g},Supported={int(supported)}")

    n_supported = len(positive) + len(negative)
    n_families = parse_float(h.get("N_Trait_Families"))
    pattern = "Unresolved"
    if (n_supported >= 2 and n_supported == len(traits) == int(h["N_Traits"])
            and (n_families is None or n_families >= 2)):
        pattern = "Opposite_Signs" if positive and negative else "Same_Sign"
    return {
        "Hotspot_ID": h["Hotspot_ID"], "CHR": h["CHR"], "Anchor_SNP": sid or "NA",
        "Effect_Allele_A1": ref[2][0] if ref else "NA",
        "N_Traits": h["N_Traits"], "N_Valid_Traits": n_valid, "N_Supported_Traits": n_supported,
        "N_Trait_Families": h.get("N_Trait_Families", "NA"), "Trait_Families": h.get("Trait_Families", "NA"),
        "N_Planned_Tests": n_tests, "Bonferroni_Cutoff": f"{cutoff:.8g}",
        "Pleiotropy_Pattern": pattern, "Scope": "Descriptive_anchor_signs_after_selection",
        "Positive_BETA_Traits": "; ".join(positive) or "-",
        "Negative_BETA_Traits": "; ".join(negative) or "-",
        "Known_Genes_In_Hotspot": h["Known_Genes_In_Hotspot"],
        "Novel_Star_TierA_In_Hotspot": h["Novel_Star_TierA_In_Hotspot"],
        "Full_Effect_Details": " | ".join(details),
    }


def build_pleiotropy_synergy_and_corr(pipe, hotspots, tier12_qtls, overview_rows, out_dir_m2):
    """Plot pairwise correlations and descriptive anchor directions for shared regions."""
    phe_df = pd.read_csv(pipe / "output" / "Stage02_Phenotype" / "traits.clean.tsv", sep="\t")
    trait_cols = [r["Trait"] for r in overview_rows if r["Trait"] in phe_df.columns]
    data = phe_df[trait_cols].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    present = data.notna().astype(int)
    (present.T @ present).to_csv(out_dir_m2 / "Phenotype_40Traits_Pearson_N.tsv", sep="\t")
    corr = data.corr(method="pearson")
    corr.to_csv(out_dir_m2 / "Phenotype_40Traits_Pearson_Corr.tsv", sep="\t", float_format="%.4f", na_rep="NA")

    fig, ax = plt.subplots(figsize=(14, 12.5), dpi=300)
    im = ax.imshow(corr.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(trait_cols)))
    ax.set_yticks(range(len(trait_cols)))
    ax.set_xticklabels(trait_cols, rotation=90, fontsize=7.5)
    ax.set_yticklabels(trait_cols, fontsize=7.5)
    cbar = plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Pearson r", fontsize=10)
    ax.set_title("Phenotypic Correlation Matrix (pairwise complete observations)", fontsize=12.5, fontweight="bold", pad=12)
    plt.tight_layout()
    fig.savefig(str(out_dir_m2 / "Fig_40Traits_Pheno_Correlation_Heatmap.png"), dpi=300)
    fig.savefig(str(out_dir_m2 / "Fig_40Traits_Pheno_Correlation_Heatmap.pdf"))
    plt.close(fig)

    flag_traits = [
        "CSQ_field_all_BLUP", "ZG_BLUP", "JYCD_BLUP", "JYKD_BLUP", "JYJD_BLUP",
        "LC_BLUP", "LK_BLUP", "QLZ_BLUP", "CKB_BLUP",
        "SSLS_BLUP", "DSLS_BLUP", "ECZG_BLUP", "YCZG_BLUP", "YXFN_BLUP", "T1_2018_Beijing"
    ]
    # One anchor per shared region. The additional heatmap traits are descriptive only.
    anchors = []
    needed = defaultdict(set)
    for h in hotspots:
        c, st, en = int(h["CHR"]), int(h["Start"]), int(h["End"])
        traits = list(dict.fromkeys(x.strip() for x in h["Traits_Raw"].split(";") if x.strip()))
        candidates = []
        for q in tier12_qtls:
            if int(q["CHR"]) == c and int(q["Start"]) <= en and int(q["End"]) >= st and q["Trait"] in traits:
                p = parse_float(q["Min_P"])
                if p is not None and 0 <= p <= 1:
                    candidates.append((p, q["Rep_SNP"], int(q["Rep_BP"])))
        _, sid, bp = min(candidates, default=(None, None, None))
        anchors.append((h, traits, sid, bp))
        if sid:
            for t in traits + flag_traits:
                needed[t].add(sid)

    refs = read_anchor_references(pipe, {sid for _, _, sid, _ in anchors if sid})
    effects = read_anchor_effects(pipe, needed, refs)
    n_tests = sum(len(traits) for _, traits, _, _ in anchors)
    syn_rows = []
    for h, traits, sid, bp in anchors:
        ref = refs.get(sid)
        if ref and ref[:2] != (str(h["CHR"]), str(bp)):
            ref = None
        syn_rows.append(summarize_anchor(h, traits, sid, ref, effects, n_tests))

    # Retain the historical path and column names for the Stage 13 workbook.
    cols_syn = [
        "Hotspot_ID", "CHR", "Anchor_SNP", "Effect_Allele_A1", "N_Traits",
        "Pleiotropy_Pattern", "Positive_BETA_Traits", "Negative_BETA_Traits",
        "Known_Genes_In_Hotspot", "Novel_Star_TierA_In_Hotspot", "Full_Effect_Details",
        "N_Valid_Traits", "N_Supported_Traits", "N_Trait_Families", "Trait_Families",
        "N_Planned_Tests", "Bonferroni_Cutoff", "Scope",
    ]
    with (out_dir_m2 / "Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_syn, delimiter="\t")
        w.writeheader()
        for r in syn_rows:
            w.writerow(r)

    # Heatmap of Top 18 hotspots x 15 flagship traits (signed Z-score, capped at [-12, 12])
    top_hs_rows = syn_rows[:18]
    mat = np.full((max(1, len(top_hs_rows)), len(flag_traits)), np.nan)
    ylabels = []
    for i, sr in enumerate(top_hs_rows):
        snp = sr["Anchor_SNP"]
        kstr = sr["Known_Genes_In_Hotspot"]
        tag_g = ""
        for star in ("Ghd7", "FZP", "NAL1", "GSE5", "GW5", "qGW8", "sd1", "FC1", "OsSMAX1", "OsPHR2", "OsAO3"):
            if star in kstr:
                tag_g = star
                break
        if not tag_g:
            tag_g = kstr.split("(")[0].split(";")[0].strip() if (kstr and kstr != "-") else "Unmatched"
        ylabels.append("{} [{}]".format(sr["Hotspot_ID"], tag_g))
        for j, t in enumerate(flag_traits):
            _, stats = effects.get((t, snp), (None, None))
            if stats is not None and sr["Effect_Allele_A1"] != "NA":
                mat[i, j] = np.clip(stats[3], -12.0, 12.0)

    fig, ax = plt.subplots(figsize=(13.5, 8.2), dpi=300)
    cmap = copy(plt.get_cmap("RdBu_r"))
    cmap.set_bad("#BDBDBD")
    im = ax.imshow(mat, cmap=cmap, vmin=-12, vmax=12, aspect="auto")
    if not top_hs_rows:
        ax.text(0.5, 0.5, "No shared regions", transform=ax.transAxes, ha="center")
    ax.set_xticks(range(len(flag_traits)))
    ax.set_xticklabels(flag_traits, rotation=42, ha="right", fontsize=8.8)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=8.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 3.0:
                ax.text(j, i, "{:+.1f}".format(v), ha="center", va="center",
                        fontsize=6.8, color="white" if abs(v) > 6.5 else "black", fontweight="bold")
    cbar = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("Signed Effect Z-score (BETA / SE, capped at +/-12)", fontsize=9.5)
    ax.set_title("Shared Region Anchors: Descriptive Z Scores for BIM A1 (gray = unavailable)",
                 fontsize=12, fontweight="bold", pad=10)
    plt.tight_layout()
    fig.savefig(str(out_dir_m2 / "Fig_Pleiotropy_Effect_Direction_Heatmap.png"), dpi=300)
    fig.savefig(str(out_dir_m2 / "Fig_Pleiotropy_Effect_Direction_Heatmap.pdf"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-dir", default="/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    ap.add_argument("--downstream-tag", default="no_bpea")
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    integ_dir = pipe / "output" / "Downstream_Integration" / tag
    s13_dir = pipe / "output" / "Stage13_Publication_Synthesis" / tag
    out_m1 = s13_dir / "01_Annotated_Manhattan"
    out_m2 = s13_dir / "02_Phenome_Pleiotropy_Map"
    out_m1.mkdir(parents=True, exist_ok=True)
    out_m2.mkdir(parents=True, exist_ok=True)

    qc = json.loads((pipe / "output" / "Stage01_GenotypeQC" / "qc_metrics.json").read_text(encoding="utf-8"))
    bonf_p = float(qc["bonf_p"])
    peff_p = float(qc["p_eff"])

    overview_rows = list(csv.DictReader((integ_dir / "00_All40_Traits_Overview.tsv").open(encoding="utf-8"), delimiter="\t"))
    known_hits = list(csv.DictReader((integ_dir / "01_Tier12_QTL_KnownGene_Hits.tsv").open(encoding="utf-8"), delimiter="\t"))
    novel_rows = list(csv.DictReader((integ_dir / "03_Novel_Star_Candidates_Ranked.tsv").open(encoding="utf-8"), delimiter="\t"))
    hotspots = list(csv.DictReader((integ_dir / "04_Pleiotropic_QTL_Hotspots.tsv").open(encoding="utf-8"), delimiter="\t"))
    master_qtls = list(csv.DictReader((pipe / "output" / "ALL40_Master_QTL_Summary.{}.tsv".format(tag)).open(encoding="utf-8"), delimiter="\t"))
    tier12_qtls = [q for q in master_qtls if q.get("Evidence_Tier") in ("Tier 1", "Tier 2")]

    # Group known & novel annotations per trait
    known_by_trait = defaultdict(list)
    for kh in known_hits:
        t = kh["Trait"]
        sym = short_symbol(kh["Known_Symbol"])
        if not sym:
            continue
        known_by_trait[t].append({
            "chr": int(kh["CHR"]),
            "q_start": int(kh["QTL_Start"]),
            "q_end": int(kh["QTL_End"]),
            "rep_bp": int(kh["Rep_BP"]),
            "label": sym,
            "matched": kh["Trait_Category_Match"] == "Yes",
            "dist": parse_float(kh["Dist_to_RepBP_kb"]) or 999.0,
            "tier_ord": 0 if kh["Evidence_Tier"] == "Tier 1" else 1,
        })
    for t in known_by_trait:
        known_by_trait[t].sort(key=lambda d: (0 if d["matched"] else 1, d["tier_ord"], d["dist"]))

    novel_by_trait = defaultdict(list)
    for nr in novel_rows:
        if nr["Priority_Class"] != "Novel_Star_TierA":
            continue
        t = nr["Trait"]
        novel_by_trait[t].append({
            "chr": int(nr["CHR"]),
            "g_start": int(nr["Gene_Start"]),
            "g_end": int(nr["Gene_End"]),
            "label": nr["Gene_ID"],
            "pure": nr["QTL_Has_Known_Gene"] == "No",
            "qk_p": float(nr["QK_FDR_Global"]),
        })
    for t in novel_by_trait:
        novel_by_trait[t].sort(key=lambda d: (0 if d["pure"] else 1, d["qk_p"]))

    # Module 1: Parallel render 40 annotated Manhattan plots
    tasks = []
    for ov in overview_rows:
        t = ov["Trait"]
        gwas_path = str(pipe / "output" / "Stage04_SingleLocus_LMM" / "std" / "rmvp_mlm.{}.gwas.tsv".format(t))
        out_png = str(out_m1 / "{}_annotated_manhattan.png".format(t))
        out_pdf = str(out_m1 / "{}_annotated_manhattan.pdf".format(t))
        meta_str = "Tier1={}, Tier2={}, Lambda={}".format(ov["Tier1_QTLs"], ov["Tier2_QTLs"], ov["Lambda_rMVP"])
        tasks.append((t, gwas_path, out_png, out_pdf, bonf_p, peff_p, known_by_trait[t], novel_by_trait[t], meta_str))

    workers = max(1, min(args.threads, len(tasks)))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(render_one_manhattan, tasks))
    ok_cnt = sum(1 for _, s in results if s.startswith("OK"))
    print("[Stage13 Part1] Annotated Manhattan plots: {}/{} OK".format(ok_cnt, len(tasks)))

    if ok_cnt != len(tasks):
        raise RuntimeError(f"Incomplete Manhattan outputs: {[(t, s) for t, s in results if not s.startswith('OK')]}")

    # Top-12 showcase grid
    top12 = [
        "CSQ_field_lowmidlat_BLUP", "ZG_BLUP", "JYJD_BLUP",
        "LK_BLUP", "QLZ_BLUP", "LC_BLUP",
        "CKB_BLUP", "SSLS_BLUP", "DSLS_BLUP",
        "ECZG_BLUP", "ZFNS_2018_Nanning", "T1_2018_Beijing",
    ]
    build_top12_grid(out_m1, top12)
    build_all40_grid(out_m1, [ov["Trait"] for ov in overview_rows])
    print("[Stage13 Part1] Top-12 and All-40 Manhattan showcase grids saved.")

    # Module 2: Phenome-wide shared QTL landscape
    build_phenome_pleiotropy_landscape(tier12_qtls, hotspots, overview_rows, out_m2)
    print("[Stage13 Part1] Phenome-wide shared QTL landscape saved.")

    # Module 5: Descriptive directions and pairwise correlations
    build_pleiotropy_synergy_and_corr(pipe, hotspots, tier12_qtls, overview_rows, out_m2)
    print("[Stage13 Part1] Shared-region anchor signs and pairwise correlations saved.")


if __name__ == "__main__":
    main()
