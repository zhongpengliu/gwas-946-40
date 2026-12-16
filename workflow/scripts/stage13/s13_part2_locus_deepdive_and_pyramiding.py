#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stage 13 Part 2:
  - Module 3 (03_Star_Locus_DeepDive_Panels):
      20 LocusZoom-style 3-panel deep-dive figures (12 Pure-New-QTL Novel_Star_TierA + Top 8 Iconic Positive Controls):
      Panel A: Local GWAS Manhattan colored by SuSiE PIP
      Panel B: Real MSU7 GFF3 exon/intron gene model + snpEff HIGH/MODERATE mutation pins
      Panel C: Individual-level genotype boxplots split by All / Indica / Japonica + Stage11 QK_Net_P
  - Module 4 (04_Subpop_Evolution_and_Pyramiding):
      Indica vs Japonica allele frequency differentiation (Fst) for all Tier 1/2 QTLs + scatter plot
      Elite allele pyramiding accumulation across 6 key agronomic traits + 926-accession pyramiding table + Top 20 elite parents
"""

import argparse
import csv
import json
import math
import os
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.linewidth"] = 0.9


MSU_RE = re.compile(r"LOC_Os\d{2}g\d{5}", re.IGNORECASE)


def parse_float(v):
    if v is None:
        return None
    s = str(v).strip()
    if not s or s.lower() in ("na", "nan", "none", "-"):
        return None
    try:
        x = float(s)
        return None if (math.isnan(x) or math.isinf(x)) else x
    except Exception:
        return None


def parse_int(v):
    x = parse_float(v)
    return int(round(x)) if x is not None else None


def short_symbol(raw):
    if not raw or raw == "-":
        return ""
    return str(raw).split("|")[0].split(";")[0].strip()


def parse_gff3_for_genes(gff3_path, target_gids):
    """Parse exact gene span, strand, and primary (.1) transcript exon coordinates for target_gids."""
    genes = {}  # gid -> dict(chr, start, end, strand, exons=[(s,e),...])
    target_set = set(target_gids)
    tx_to_gene = {}
    with open(gff3_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            if ftype not in ("gene", "mRNA", "exon"):
                continue
            attrs = {}
            for kv in p[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = v
            if ftype == "gene":
                gid = attrs.get("ID", "")
                if gid in target_set:
                    genes[gid] = {
                        "chr": p[0], "start": int(p[3]), "end": int(p[4]),
                        "strand": p[6], "exons": [], "primary_tx": None,
                    }
            elif ftype == "mRNA":
                parent = attrs.get("Parent", "")
                if parent in genes:
                    tx = attrs.get("ID", "")
                    if genes[parent]["primary_tx"] is None or tx.endswith(".1"):
                        genes[parent]["primary_tx"] = tx
                    tx_to_gene[tx] = parent
            elif ftype == "exon":
                parent_tx = attrs.get("Parent", "")
                gid = tx_to_gene.get(parent_tx)
                if gid and genes[gid]["primary_tx"] == parent_tx:
                    genes[gid]["exons"].append((int(p[3]), int(p[4])))
    for gid in genes:
        genes[gid]["exons"].sort()
    return genes


def parse_snpeff_positions(vcf_path, target_gids):
    """Return dict[gid] -> list of (pos_int, impact, label_str) for HIGH/MODERATE variants."""
    out = defaultdict(list)
    seen = defaultdict(set)
    tset = set(target_gids)
    if not os.path.isfile(vcf_path):
        return out
    with open(vcf_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            pos = int(p[1])
            info = p[7]
            ann = ""
            for kv in info.split(";"):
                if kv.startswith("ANN="):
                    ann = kv[4:]
                    break
            if not ann:
                continue
            for entry in ann.split(","):
                f = entry.split("|")
                if len(f) < 11:
                    continue
                impact = f[2]
                if impact not in ("HIGH", "MODERATE"):
                    continue
                gid_raw = f[3].strip() or f[4].strip()
                m = MSU_RE.search(gid_raw)
                if not m:
                    continue
                gid = "LOC_Os" + m.group(0)[6:8] + "g" + m.group(0)[9:]
                if gid not in tset:
                    continue
                lbl = f[10].strip() or f[9].strip() or f[1].split("&")[0]
                if (pos, lbl) not in seen[gid]:
                    seen[gid].add((pos, lbl))
                    out[gid].append((pos, impact, lbl))
    return out


def extract_plink_genotypes(plink_bin, bfile_prefix, snp_list, work_dir):
    """Extract dosage matrix (0, 1, 2 copies of counted allele) for snp_list via PLINK --recode A."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    snps_file = work_dir / "extract_snps.list"
    out_pref = work_dir / "extracted_geno"
    uniq_snps = sorted(set(s for s in snp_list if s))
    if not uniq_snps:
        # An empty Tier 1/2 list is a valid outcome. Keep panel IDs for coverage reporting.
        fam = pd.read_csv(str(bfile_prefix) + ".fam", sep=r"\s+", header=None, usecols=[1])
        return pd.DataFrame(index=pd.Index(fam[1], name="IID")), {}, {}
    snps_file.write_text("\n".join(uniq_snps) + "\n", encoding="utf-8")
    subprocess.run(
        [plink_bin, "--bfile", str(bfile_prefix), "--extract", str(snps_file),
         "--recode", "A", "--out", str(out_pref), "--allow-extra-chr"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    raw_df = pd.read_csv(str(out_pref) + ".raw", sep=r"\s+", low_memory=False)
    # Build mapping snp_id -> (col_name, counted_allele)
    snp_col_map = {}
    for col in raw_df.columns[6:]:
        if "_" in col:
            snp_id, allele = col.rsplit("_", 1)
            snp_col_map[snp_id] = (col, allele)
    raw_df = raw_df.set_index("IID")
    # Also read bim for both alleles
    bim_alleles = {}
    with open(str(bfile_prefix) + ".bim", "r", encoding="utf-8") as fh:
        snp_set = set(uniq_snps)
        for line in fh:
            parts = line.split()
            if parts[1] in snp_set:
                bim_alleles[parts[1]] = (parts[4], parts[5])  # (A1_minor, A2_major)
    return raw_df, snp_col_map, bim_alleles


def render_deepdive_panel(target, pipe, tag, gff_info, phe_df, meta_df, geno_df, snp_col_map, bim_alleles, bonf_p, out_dir):
    """Render 3-panel LocusZoom + Exon/Mutation + Indica/Japonica Genotype Boxplot."""
    trait = target["Trait"]
    qid = target["QTL_ID"]
    gid = target["Gene_ID"]
    chrom = int(target["CHR"])
    g_start = int(target["Gene_Start"])
    g_end = int(target["Gene_End"])
    rep_snp = target["Rep_SNP"]
    rep_bp = int(target["Rep_BP"])
    is_known = target["Is_Known"]
    label_name = target["Display_Label"]
    qk_p_str = target["QK_Net_Contrast_P"]
    hap_sum = target["Major_Hap_Effect_Summary"]

    win_lo = max(1, min(g_start, rep_bp) - 200_000)
    win_hi = max(g_end, rep_bp) + 200_000

    # Read local GWAS slice
    gwas_path = pipe / "output" / "Stage04_SingleLocus_LMM" / "std" / "rmvp_mlm.{}.gwas.tsv".format(trait)
    loc_bp, loc_p, loc_snp = [], [], []
    with gwas_path.open("r", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_snp, i_chr, i_bp, i_p = hdr.index("SNP"), hdr.index("CHR"), hdr.index("BP"), hdr.index("P")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if int(p[i_chr]) != chrom:
                continue
            bp = int(p[i_bp])
            if win_lo <= bp <= win_hi:
                pv = parse_float(p[i_p])
                if pv is not None and pv > 0:
                    loc_snp.append(p[i_snp])
                    loc_bp.append(bp / 1e6)
                    loc_p.append(-math.log10(max(pv, 1e-300)))
    loc_bp = np.asarray(loc_bp)
    loc_p = np.asarray(loc_p)

    # Read SuSiE PIPs for this trait
    pip_map = {}
    pip_path = pipe / "output" / "traits" / trait / tag / "Stage09_FineMapping_Audit" / "susie_inf" / "susie_all_pips.tsv"
    if pip_path.is_file():
        with pip_path.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pv = parse_float(r.get("PIP"))
                if pv is not None and r.get("QTL_ID") == qid and r.get("converged") == "Yes":
                    sid = r.get("SNP", "")
                    if sid not in pip_map or pv > pip_map[sid]:
                        pip_map[sid] = pv
    loc_pip = np.asarray([pip_map.get(s, np.nan) for s in loc_snp])

    # Read snpEff mutations for this gene
    vcf_path = pipe / "output" / "traits" / trait / tag / "Stage10_Functional_MultiOmics" / "snpeff" / "tier12_all.ann.vcf"
    muts = parse_snpeff_positions(str(vcf_path), [gid]).get(gid, [])

    fig = plt.figure(figsize=(10.5, 9.2), dpi=300)
    gs = fig.add_gridspec(3, 1, height_ratios=[2.4, 1.1, 2.2], hspace=0.34)

    # --- Panel A: Local Manhattan colored by SuSiE PIP ---
    ax1 = fig.add_subplot(gs[0])
    ax1.axvspan(g_start / 1e6, g_end / 1e6, color="#FFF176", alpha=0.55, zorder=1, label="Candidate Gene Span")
    unavailable = ~np.isfinite(loc_pip)
    if unavailable.any():
        ax1.scatter(loc_bp[unavailable], loc_p[unavailable], s=8, color="#CCCCCC", label="No formal PIP")
    m_low = loc_pip < 0.05
    m_mid = (loc_pip >= 0.05) & (loc_pip < 0.50)
    m_hi = loc_pip >= 0.50
    if np.any(m_low):
        ax1.scatter(loc_bp[m_low], loc_p[m_low], s=10, c="#90A4AE", alpha=0.65, edgecolors="none", zorder=2, label="SuSiE PIP < 0.05")
    if np.any(m_mid):
        ax1.scatter(loc_bp[m_mid], loc_p[m_mid], s=26, c="#FB8C00", alpha=0.90, edgecolor="white", lw=0.3, zorder=3, label="0.05 <= PIP < 0.50")
    if np.any(m_hi):
        ax1.scatter(loc_bp[m_hi], loc_p[m_hi], s=48, c="#C62828", alpha=0.95, edgecolor="white", lw=0.4, zorder=4, label="SuSiE PIP >= 0.50")
    # Mark lead SNP
    if rep_snp in loc_snp:
        li = loc_snp.index(rep_snp)
        ax1.scatter([loc_bp[li]], [loc_p[li]], s=90, marker="D", color="#6A1B9A", edgecolor="white", lw=0.7, zorder=5, label="Lead SNP ({})".format(rep_snp))

    ax1.axhline(-math.log10(bonf_p), color="#C0392B", ls="--", lw=0.9)
    ax1.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax1.set_ylabel(r"$-\log_{10}(P)$ (rMVP MLM)", fontsize=9.5)
    ax1.set_xlabel("Chr{} Position (Mb)".format(chrom), fontsize=9.2)
    kind_tag = "Catalog overlap" if is_known else "Tier A Candidate (catalog unmatched)"
    ax1.set_title("{} | {} ({})  —  {} [{}]".format(trait, qid, target["Evidence_Tier"], label_name, kind_tag),
                  fontsize=11.0, fontweight="bold", pad=8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", ncol=2)

    # --- Panel B: Gene Exon/Intron Structure + snpEff Functional Mutations ---
    ax2 = fig.add_subplot(gs[1])
    gdata = gff_info.get(gid)
    if gdata:
        gs_kb = gdata["start"] / 1e3
        ge_kb = gdata["end"] / 1e3
        span_kb = max(0.5, ge_kb - gs_kb)
        pad_kb = span_kb * 0.12
        ax2.plot([gs_kb, ge_kb], [0.5, 0.5], color="#37474F", lw=1.8, zorder=2)
        ex_col = "#B71C1C" if is_known else "#1565C0"
        for es, ee in gdata["exons"]:
            rect = mpatches.Rectangle((es / 1e3, 0.34), max(0.02, (ee - es) / 1e3), 0.32,
                                      facecolor=ex_col, edgecolor="#263238", lw=0.6, zorder=3)
            ax2.add_patch(rect)
        # Plot up to 6 key coding mutations with fanned-out non-overlapping labels
        muts_sorted = sorted(muts, key=lambda x: (0 if x[1] == "HIGH" else 1, x[0]))[:6]
        muts_sorted.sort(key=lambda x: x[0])
        n_m = len(muts_sorted)
        if n_m > 0:
            x_slots = np.linspace(gs_kb - pad_kb * 0.25, ge_kb + pad_kb * 0.25, max(n_m, 2)) if n_m > 1 else [muts_sorted[0][0] / 1e3]
            for idx_m, (mpos, mimp, mlbl) in enumerate(muts_sorted):
                mx = mpos / 1e3
                tx = x_slots[idx_m] if n_m > 1 else mx
                pin_col = "#D50000" if mimp == "HIGH" else "#E65100"
                ty = 0.88 + (idx_m % 2) * 0.24
                ax2.scatter([mx], [0.66], s=24, color=pin_col, zorder=5)
                ax2.annotate(
                    mlbl,
                    xy=(mx, 0.66),
                    xytext=(tx, ty),
                    fontsize=7.3,
                    color=pin_col,
                    ha="center",
                    va="bottom",
                    fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.14", facecolor="#FFF8F0", edgecolor=pin_col, lw=0.45, alpha=0.92),
                    arrowprops=dict(arrowstyle="-", color=pin_col, lw=0.75),
                    zorder=6,
                )
        strand_txt = "5' -> 3' (+)" if gdata["strand"] == "+" else "3' <- 5' (-)"
        ax2.set_xlim(gs_kb - pad_kb * 1.15, ge_kb + pad_kb * 1.15)
        ax2.set_ylim(0.1, 1.42)
        ax2.set_yticks([])
        ax2.set_xlabel("Gene Coordinates on Chr{} (kb)  |  {}  |  {} exons, {} HIGH/MOD coding variants".format(
            chrom, strand_txt, len(gdata["exons"]), len(muts)), fontsize=8.8)
        ax2.set_title("Gene Model: {} ({})".format(gid, target.get("Short_Note", "")[:72]), fontsize=9.5, fontweight="bold")
    else:
        ax2.text(0.5, 0.5, "Gene structure not found in GFF3 for {}".format(gid), ha="center", va="center")
        ax2.axis("off")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    # --- Panel C: Genotype Effect Stratified by All / Indica / Japonica ---
    ax3 = fig.add_subplot(gs[2])
    if rep_snp in snp_col_map and trait in phe_df.columns:
        col_name, counted_al = snp_col_map[rep_snp]
        a1, a2 = bim_alleles.get(rep_snp, (counted_al, "Ref"))
        other_al = a2 if counted_al == a1 else a1
        g_series = geno_df[col_name]
        merged = pd.DataFrame({
            "geno": g_series,
            "pheno": phe_df.set_index("Taxa")[trait],
            "subsp": meta_df.set_index("Taxa")["亚种"],
        }).dropna()
        # Keep homozygous alleles (0 = other/other, 2 = counted/counted)
        merged = merged[merged["geno"].isin([0.0, 2.0])]
        al0_lbl = "{}/{}".format(other_al, other_al)
        al2_lbl = "{}/{}".format(counted_al, counted_al)

        strata = [
            ("All", merged),
            ("Indica", merged[merged["subsp"] == "Indica"]),
            ("Japonica", merged[merged["subsp"] == "Japonica"]),
        ]
        positions = []
        box_data = []
        box_colors = []
        xtick_pos = []
        xtick_lbl = []
        p_texts = []
        x_cur = 1.0
        for s_name, sdf in strata:
            v0 = sdf[sdf["geno"] == 0.0]["pheno"].to_numpy()
            v2 = sdf[sdf["geno"] == 2.0]["pheno"].to_numpy()
            positions.extend([x_cur, x_cur + 0.8])
            box_data.extend([v0 if len(v0) > 0 else np.array([np.nan]), v2 if len(v2) > 0 else np.array([np.nan])])
            box_colors.extend(["#42A5F5", "#EF5350"])
            xtick_pos.extend([x_cur, x_cur + 0.8])
            xtick_lbl.extend(["{}\n{}\n(n={})".format(s_name, al0_lbl, len(v0)),
                              "{}\n{}\n(n={})".format(s_name, al2_lbl, len(v2))])
            if len(v0) >= 5 and len(v2) >= 5:
                _, pval = stats.mannwhitneyu(v0, v2, alternative="two-sided")
                p_texts.append((x_cur + 0.4, "P = {:.2e}".format(pval) if pval < 1e-3 else "P = {:.3f}".format(pval)))
            else:
                p_texts.append((x_cur + 0.4, "n<5"))
            x_cur += 2.5

        bp_obj = ax3.boxplot(
            [d[~np.isnan(d)] if len(d[~np.isnan(d)]) > 0 else [np.nan] for d in box_data],
            positions=positions, widths=0.55, patch_artist=True, showfliers=False,
            medianprops=dict(color="black", lw=1.4),
        )
        for i_b, (patch, col, d) in enumerate(zip(bp_obj["boxes"], box_colors, box_data)):
            if len(d[~np.isnan(d)]) > 0:
                patch.set_facecolor(col)
                patch.set_alpha(0.65)
            else:
                patch.set_visible(False)
                bp_obj["medians"][i_b].set_visible(False)

        # Jittered sample points
        rng = np.random.default_rng(2026)
        for pos_x, d, col in zip(positions, box_data, box_colors):
            valid = d[~np.isnan(d)]
            if len(valid) > 0:
                jx = rng.normal(pos_x, 0.08, size=len(valid))
                ax3.scatter(jx, valid, s=6, color=col, alpha=0.35, edgecolors="none", zorder=2, rasterized=True)

        y_vals = merged["pheno"].to_numpy()
        y_hi = float(np.nanmax(y_vals)) if len(y_vals) else 1.0
        y_lo = float(np.nanmin(y_vals)) if len(y_vals) else 0.0
        y_span = max(1e-3, y_hi - y_lo)
        for px, pt in p_texts:
            ax3.text(px, y_hi + y_span * 0.05, pt, ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#263238")

        ax3.set_ylim(y_lo - y_span * 0.06, y_hi + y_span * 0.19)
        ax3.set_xticks(xtick_pos)
        ax3.set_xticklabels(xtick_lbl, fontsize=8.0)
        ax3.set_ylabel(trait, fontsize=9.5)
        ax3.set_title("Subspecies-Stratified Allele Effect ({})  |  Stage11 Coding-Hap QK_Net_P = {}".format(rep_snp, qk_p_str),
                      fontsize=9.3, fontweight="bold")
    else:
        ax3.text(0.5, 0.5, "Genotype unavailable for {}".format(rep_snp), ha="center", va="center")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    safe_lbl = re.sub(r"[^A-Za-z0-9_.-]+", "_", label_name)[:28]
    prefix = "{}_{}_{}_{}".format("01_Known" if is_known else "02_Novel", trait, gid, safe_lbl)
    fig.savefig(str(out_dir / "{}.png".format(prefix)), dpi=300, bbox_inches="tight")
    fig.savefig(str(out_dir / "{}.pdf".format(prefix)), bbox_inches="tight")
    plt.close(fig)
    return prefix


def run_module4_subpop_and_pyramiding(pipe, tag, tier12_qtls, novel_rows, known_hits, phe_df, meta_df, geno_df, snp_col_map, bim_alleles, out_m4):
    """Module 4: Indica vs Japonica Allele Differentiation + Elite Allele Pyramiding & Top 20 Parents."""
    subsp_map = meta_df.set_index("Taxa")["亚种"].to_dict()
    ind_ids = [i for i in geno_df.index if subsp_map.get(i) == "Indica"]
    jap_ids = [i for i in geno_df.index if subsp_map.get(i) == "Japonica"]

    # Map (Trait, QTL_ID) -> known label / novel TierA label
    qtl_known_sym = {}
    for kh in known_hits:
        k = (kh["Trait"], kh["QTL_ID"])
        if k not in qtl_known_sym or kh["Trait_Category_Match"] == "Yes":
            qtl_known_sym[k] = short_symbol(kh["Known_Symbol"])
    qtl_novel_gid = {}
    for nr in novel_rows:
        if nr["Priority_Class"] == "Novel_Star_TierA":
            k = (nr["Trait"], nr["QTL_ID"])
            if k not in qtl_novel_gid:
                qtl_novel_gid[k] = nr["Gene_ID"]

    # 4A. Subspecies allele frequency & Fst for all Tier 1/2 QTLs
    diff_rows = []
    for q in tier12_qtls:
        t = q["Trait"]
        qid = q["QTL_ID"]
        snp = q["Rep_SNP"]
        if snp not in snp_col_map:
            continue
        col_name, al = snp_col_map[snp]
        g_all = geno_df[col_name].dropna()
        g_ind = geno_df.loc[ind_ids, col_name].dropna()
        g_jap = geno_df.loc[jap_ids, col_name].dropna()
        if len(g_ind) < 20 or len(g_jap) < 20:
            continue
        f_all = float(g_all.mean()) / 2.0
        f_ind = float(g_ind.mean()) / 2.0
        f_jap = float(g_jap.mean()) / 2.0
        dfreq = f_ind - f_jap
        denom = (f_ind + f_jap) * (2.0 - f_ind - f_jap)
        fst = ((f_ind - f_jap) ** 2) / denom if denom > 1e-9 else 0.0
        fst = max(0.0, min(1.0, fst))

        if abs(dfreq) >= 0.40 or fst >= 0.25:
            cls = "Indica_Japonica_Divergent"
        elif abs(dfreq) >= 0.20:
            cls = "Moderate_Subpop_Shift"
        elif min(f_ind, 1.0 - f_ind) >= 0.05 and min(f_jap, 1.0 - f_jap) >= 0.05:
            cls = "Within_Subpop_Polymorphic"
        else:
            cls = "Rare_or_Subpop_Specific"

        diff_rows.append({
            "Trait": t,
            "QTL_ID": qid,
            "Evidence_Tier": q["Evidence_Tier"],
            "CHR": q["CHR"],
            "Rep_SNP": snp,
            "Counted_Allele": al,
            "Min_P": q["Min_P"],
            "Freq_All": "{:.4f}".format(f_all),
            "Freq_Indica": "{:.4f}".format(f_ind),
            "Freq_Japonica": "{:.4f}".format(f_jap),
            "Delta_Ind_minus_Jap": "{:+.4f}".format(dfreq),
            "Wright_Fst": "{:.4f}".format(fst),
            "Differentiation_Class": cls,
            "Known_Gene_In_QTL": qtl_known_sym.get((t, qid), "-"),
            "Novel_TierA_Gene": qtl_novel_gid.get((t, qid), "-"),
            "_f_ind": f_ind,
            "_f_jap": f_jap,
            "_fst": fst,
        })

    diff_rows.sort(key=lambda x: (-x["_fst"], x["Trait"]))
    cols_diff = [
        "Trait", "QTL_ID", "Evidence_Tier", "CHR", "Rep_SNP", "Counted_Allele", "Min_P",
        "Freq_All", "Freq_Indica", "Freq_Japonica", "Delta_Ind_minus_Jap", "Wright_Fst",
        "Differentiation_Class", "Known_Gene_In_QTL", "Novel_TierA_Gene"
    ]
    with (out_m4 / "Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_diff, delimiter="\t")
        w.writeheader()
        for r in diff_rows:
            w.writerow({k: r[k] for k in cols_diff})

    # Plot Indica vs Japonica Allele Frequency Scatter
    fig, ax = plt.subplots(figsize=(7.8, 7.2), dpi=300)
    cmap_cls = {
        "Indica_Japonica_Divergent": ("#C62828", "Indica-Japonica Divergent (Fst>=0.25 or |df|>=0.4)"),
        "Moderate_Subpop_Shift": ("#FB8C00", "Moderate Subspecies Shift (0.2<=|df|<0.4)"),
        "Within_Subpop_Polymorphic": ("#1565C0", "Within-Subpop Polymorphic (both MAF>=5%)"),
        "Rare_or_Subpop_Specific": ("#78909C", "Rare / Subspecies-Specific"),
    }
    ax.plot([0, 1], [0, 1], color="#B0BEC5", ls="--", lw=1.0, zorder=1)
    ax.fill_between([0, 1], np.clip(np.array([0, 1]) - 0.2, 0, 1), np.clip(np.array([0, 1]) + 0.2, 0, 1),
                    color="#E3F2FD", alpha=0.35, zorder=0)
    for cls, (col, lbl) in cmap_cls.items():
        sub = [r for r in diff_rows if r["Differentiation_Class"] == cls]
        if sub:
            ax.scatter([r["_f_ind"] for r in sub], [r["_f_jap"] for r in sub],
                       s=34, color=col, alpha=0.80, edgecolor="white", lw=0.4, label="{} (n={})".format(lbl, len(sub)), zorder=3)
    # Annotate up to 10 iconic loci
    labeled_syms = set()
    for r in diff_rows:
        sym = r["Known_Gene_In_QTL"]
        if sym in ("GSE5", "GW5", "FZP", "NAL1", "Ghd7", "qGW8", "sd1", "FC1", "OsSMAX1") and sym not in labeled_syms:
            labeled_syms.add(sym)
            ax.annotate(sym, xy=(r["_f_ind"], r["_f_jap"]),
                        xytext=(min(0.95, r["_f_ind"] + 0.04), max(0.05, r["_f_jap"] - 0.05)),
                        fontsize=8.5, fontweight="bold", fontstyle="italic", color="#263238",
                        arrowprops=dict(arrowstyle="-", color="#455A64", lw=0.6))
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("Allele Frequency in Indica (n = {})".format(len(ind_ids)), fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Allele Frequency in Japonica (n = {})".format(len(jap_ids)), fontsize=10.5, fontweight="bold")
    ax.set_title("Subspecies Differentiation of {} Tier 1/2 QTL Lead Alleles (Indica vs. Japonica)".format(len(diff_rows)), fontsize=11.5, fontweight="bold", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if diff_rows:
        ax.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white")
    plt.tight_layout()
    fig.savefig(str(out_m4 / "Fig_Indica_Japonica_Allele_Freq_Scatter.png"), dpi=300)
    fig.savefig(str(out_m4 / "Fig_Indica_Japonica_Allele_Freq_Scatter.pdf"))
    plt.close(fig)

    # 4B. Elite Allele Pyramiding across 6 Flagship Breeding Traits
    # (trait, display_title, direction: +1 higher is elite, -1 lower is elite)
    breed_targets = [
        ("QLZ_BLUP", "1000-Grain Weight (QLZ_BLUP, g)", +1),
        ("SSLS_BLUP", "Filled Grains/Panicle (SSLS_BLUP)", +1),
        ("LK_BLUP", "Grain Width (LK_BLUP, mm)", +1),
        ("ZG_BLUP", "Semi-Dwarf Plant Height (ZG_BLUP, cm)", -1),
        ("JYJD_BLUP", "Erect Flag Leaf Angle (JYJD_BLUP, deg)", -1),
        ("T1_2018_Beijing", "Blight Resistance T1 Lesion (cm)", -1),
    ]

    phe_idx = phe_df.set_index("Taxa")
    meta_idx = meta_df.set_index("Taxa")

    pyramiding_scores = pd.DataFrame(index=geno_df.index)
    pyramiding_scores["品种名"] = [meta_idx.loc[i, "品种名"] if i in meta_idx.index else "" for i in geno_df.index]
    pyramiding_scores["亚种"] = [meta_idx.loc[i, "亚种"] if i in meta_idx.index else "" for i in geno_df.index]
    pyramiding_scores["Z编号"] = [meta_idx.loc[i, "Z编号"] if i in meta_idx.index else "" for i in geno_df.index]

    top_parents_rows = []
    cv_audit_rows = []
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2), dpi=300)

    for idx_t, (t, title_en, direction) in enumerate(breed_targets):
        ax = axes[idx_t // 3, idx_t % 3]
        audit = {
            "Trait": t, "N_Selected_Loci": 0, "N_Valid_Pheno_70pctCalled": 0,
            "InSample_R2": "NA", "InSample_P": "NA", "CV5_N_Evaluated": 0,
            "CV5_Coverage": "NA", "CV5_Signed_R2": "NA", "CV5_RMSE": "NA",
            "Scope_Note": "Direction_and_Slope_CV_Only_FullPanel_QTL_Discovery",
            "Status": "NO_USABLE_LOCI", "CV5_Status": "NOT_RUN",
        }
        cv_audit_rows.append(audit)
        ax.set_title(title_en, fontsize=8.8)
        if t not in phe_idx:
            audit["Status"] = "MISSING_PHENOTYPE_COLUMN"
            ax.set_axis_off()
            continue
        # Pick physically spaced Tier 1/2 QTL lead SNPs (>= 1 Mb apart on same chr, sorted by Min_P)
        t_qtls = [q for q in tier12_qtls if q["Trait"] == t and q["Rep_SNP"] in snp_col_map]
        t_qtls.sort(key=lambda q: parse_float(q["Min_P"]) or 1.0)
        sel_qtls = []
        for q in t_qtls:
            c, bp = int(q["CHR"]), int(q["Rep_BP"])
            if any(int(s["CHR"]) == c and abs(int(s["Rep_BP"]) - bp) < 1_000_000 for s in sel_qtls):
                continue
            sel_qtls.append(q)
            if len(sel_qtls) >= 10:
                break

        y_all = pd.to_numeric(phe_idx[t].reindex(geno_df.index), errors="coerce").replace([np.inf, -np.inf], np.nan)
        fav_sum = pd.Series(0.0, index=geno_df.index)
        called_cnt = pd.Series(0.0, index=geno_df.index)
        used_locus_cols = []
        for q in sel_qtls:
            snp = q["Rep_SNP"]
            col_name, _ = snp_col_map[snp]
            g = geno_df[col_name]
            common = pd.concat([g, y_all], axis=1).dropna()
            if len(common) < 50:
                continue
            # Determine which homozygous state (0 vs 2) is favorable empirically (in-sample descriptive)
            m0 = common[common[col_name] == 0.0][t].mean()
            m2 = common[common[col_name] == 2.0][t].mean()
            if math.isnan(m0) or math.isnan(m2):
                continue
            valid_g = g.notna()
            if (direction == +1 and m2 >= m0) or (direction == -1 and m2 <= m0):
                fav_sum = fav_sum + (g / 2.0).where(valid_g, 0.0)
            else:
                fav_sum = fav_sum + ((2.0 - g) / 2.0).where(valid_g, 0.0)
            called_cnt = called_cnt + valid_g.astype(float)
            used_locus_cols.append(col_name)

        n_used_loci = len(used_locus_cols)
        audit["N_Selected_Loci"] = n_used_loci
        if n_used_loci == 0:
            ax.set_axis_off()
            ax.text(0.5, 0.5, "No usable loci", ha="center", transform=ax.transAxes)
            continue

        # Require >=70% non-missing genotypes across selected loci (NEVER fabricate missing as het 1.0)
        min_called = max(1, math.ceil(0.70 * n_used_loci))
        fav_prop = pd.Series(np.where(called_cnt >= min_called, fav_sum / np.maximum(called_cnt, 1.0), np.nan), index=geno_df.index)
        fav_scaled = fav_prop * float(n_used_loci)
        fav_int = fav_scaled.round()
        df_p = pd.DataFrame({"n_fav": fav_int, "fav_scaled": fav_scaled, "y": y_all}).dropna()
        audit["N_Valid_Pheno_70pctCalled"] = len(df_p)
        if len(df_p) < 3 or df_p["fav_scaled"].nunique() < 2 or df_p["y"].nunique() < 2:
            audit["Status"] = "INSUFFICIENT_DATA" if len(df_p) < 3 else "CONSTANT_SCORE_OR_PHENOTYPE"
            ax.set_axis_off()
            ax.text(0.5, 0.5, "Insufficient data or variation", ha="center", transform=ax.transAxes)
            continue
        audit["Status"] = "OK"
        pyramiding_scores["{}_EliteN(/{})".format(t, n_used_loci)] = fav_int
        pyramiding_scores["{}_CalledLoci".format(t)] = called_cnt.astype(int)
        pyramiding_scores["{}_Pheno".format(t)] = y_all.round(3)

        slope, intercept, r_val, p_val, _ = stats.linregress(df_p["fav_scaled"], df_p["y"])

        # 5-fold out-of-fold cross-validation of favorable allele direction & linear slope
        # (Note: QTL discovery itself was performed on the full panel; CV evaluates direction/slope stability,
        #  NOT independent out-of-sample breeding accuracy. Signed R2 is preserved without clamping negative values!)
        cv_r2 = float("nan")
        cv_rmse = float("nan")
        cv_n_valid = 0
        valid_ids = df_p.index.to_numpy()
        if len(valid_ids) >= 50:
            rng = np.random.default_rng(2026 + idx_t)
            perm = rng.permutation(len(valid_ids))
            folds = np.array_split(perm, 5)
            oof_pred = np.full(len(valid_ids), np.nan, dtype=float)
            y_vec = y_all.loc[valid_ids].to_numpy(dtype=float)
            G_sub = geno_df.loc[valid_ids, used_locus_cols].to_numpy(dtype=float)
            for f_idx in range(5):
                te = folds[f_idx]
                tr = np.concatenate([folds[j] for j in range(5) if j != f_idx])
                tr_score = np.zeros(len(tr), dtype=float)
                tr_cnt = np.zeros(len(tr), dtype=float)
                te_score = np.zeros(len(te), dtype=float)
                te_cnt = np.zeros(len(te), dtype=float)
                for col_j in range(n_used_loci):
                    g_tr = G_sub[tr, col_j]
                    g_te = G_sub[te, col_j]
                    ok0 = (~np.isnan(g_tr)) & (g_tr == 0.0)
                    ok2 = (~np.isnan(g_tr)) & (g_tr == 2.0)
                    if ok0.sum() < 5 or ok2.sum() < 5:
                        continue
                    m0_tr = float(np.mean(y_vec[tr][ok0]))
                    m2_tr = float(np.mean(y_vec[tr][ok2]))
                    two_is_fav = (direction == +1 and m2_tr >= m0_tr) or (direction == -1 and m2_tr <= m0_tr)
                    ok_tr = ~np.isnan(g_tr)
                    ok_te = ~np.isnan(g_te)
                    if two_is_fav:
                        tr_score[ok_tr] += g_tr[ok_tr] / 2.0
                        te_score[ok_te] += g_te[ok_te] / 2.0
                    else:
                        tr_score[ok_tr] += (2.0 - g_tr[ok_tr]) / 2.0
                        te_score[ok_te] += (2.0 - g_te[ok_te]) / 2.0
                    tr_cnt[ok_tr] += 1.0
                    te_cnt[ok_te] += 1.0
                ok_fit = tr_cnt >= min_called
                ok_eval = te_cnt >= min_called
                if ok_fit.sum() >= 20 and ok_eval.sum() >= 1:
                    x_tr = (tr_score[ok_fit] / tr_cnt[ok_fit]) * float(n_used_loci)
                    x_te = (te_score[ok_eval] / te_cnt[ok_eval]) * float(n_used_loci)
                    y_tr = y_vec[tr][ok_fit]
                    if np.ptp(x_tr) == 0 or np.ptp(y_tr) == 0:
                        continue
                    sl_f, ic_f, _, _, _ = stats.linregress(x_tr, y_tr)
                    oof_pred[te[ok_eval]] = ic_f + sl_f * x_te
            ok_oof = np.isfinite(oof_pred)
            cv_n_valid = int(ok_oof.sum())
            if cv_n_valid >= 30:
                resid = y_vec[ok_oof] - oof_pred[ok_oof]
                ss_res = float(np.sum(resid ** 2))
                ss_tot = float(np.sum((y_vec[ok_oof] - np.mean(y_vec[ok_oof])) ** 2))
                cv_r2 = (1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
                cv_rmse = float(np.sqrt(np.mean(resid ** 2)))
        audit.update({
            "CV5_Status": ("INSUFFICIENT_DATA" if len(valid_ids) < 50 else
                           "INSUFFICIENT_PREDICTIONS" if cv_n_valid < 30 else
                           "CONSTANT_EVALUATED_PHENOTYPE" if not math.isfinite(cv_r2) else "OK"),
            "InSample_R2": "{:.4f}".format(r_val ** 2),
            "InSample_P": "{:.3e}".format(p_val),
            "CV5_N_Evaluated": cv_n_valid,
            "CV5_Coverage": "{:.3f}".format(cv_n_valid / max(1, len(df_p))),
            "CV5_Signed_R2": "{:.4f}".format(cv_r2) if not math.isnan(cv_r2) else "NA",
            "CV5_RMSE": "{:.4f}".format(cv_rmse) if not math.isnan(cv_rmse) else "NA",
        })

        grp = df_p.groupby("n_fav")["y"].agg(["count", "mean", "sem"]).reset_index()
        grp_plot = grp[grp["count"] >= 5]
        if grp_plot.empty:
            ax.text(0.5, 0.5, "No groups with n >= 5", ha="center", transform=ax.transAxes)
        else:
            ax.errorbar(grp_plot["n_fav"], grp_plot["mean"], yerr=grp_plot["sem"],
                    fmt="o-", color="#1565C0" if direction == +1 else "#C62828",
                    ecolor="#546E7A", elinewidth=1.2, capsize=3.5, markersize=6, lw=1.8, zorder=3)
            x_line = np.linspace(grp_plot["n_fav"].min(), grp_plot["n_fav"].max(), 50)
            ax.plot(x_line, intercept + slope * x_line, color="#263238", ls="--", lw=1.1, alpha=0.8)
        for _, gr in grp_plot.iterrows():
            ax.text(gr["n_fav"], gr["mean"] + (gr["sem"] if not math.isnan(gr["sem"]) else 0) + (df_p["y"].std() * 0.06),
                    "n={}".format(int(gr["count"])), ha="center", va="bottom", fontsize=7.0, color="#455A64")
        cv_txt = " | 5-fold direction/slope CV R2={:.3f}".format(cv_r2) if not math.isnan(cv_r2) else ""
        ax.set_title("{}\n({} Tier1/2 loci | In-sample R2={:.3f}{})".format(
            title_en, n_used_loci, r_val ** 2, cv_txt), fontsize=8.8, fontweight="bold")
        ax.set_xlabel("Favorable Alleles (Called >=70% Loci, Scaled)", fontsize=8.5)
        ax.set_ylabel("Phenotype Mean +/- SE", fontsize=8.8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", ls=":", alpha=0.35)

        # Top 20 elite accessions for this trait (excluding accessions with <70% called loci)
        df_top = pd.DataFrame({
            "Taxa": geno_df.index,
            "品种名": pyramiding_scores["品种名"].values,
            "亚种": pyramiding_scores["亚种"].values,
            "Z编号": pyramiding_scores["Z编号"].values,
            "Elite_Alleles": fav_int.values,
            "Called_Loci": called_cnt.astype(int).values,
            "Total_Loci": n_used_loci,
            "Phenotype": y_all.values,
        }).dropna(subset=["Phenotype", "Elite_Alleles"])
        df_top = df_top.sort_values(
            by=["Elite_Alleles", "Called_Loci", "Phenotype"],
            ascending=[False, False, direction == -1]
        ).head(20)
        for rank_i, (_, rr) in enumerate(df_top.iterrows(), start=1):
            top_parents_rows.append({
                "Breeding_Trait": t,
                "Target_Direction": "Higher" if direction == +1 else "Lower",
                "Rank": rank_i,
                "Taxa": rr["Taxa"],
                "品种名": rr["品种名"],
                "亚种": rr["亚种"],
                "Z编号": rr["Z编号"],
                "Elite_Alleles_Carried": int(rr["Elite_Alleles"]),
                "Total_Independent_QTLs": int(rr["Total_Loci"]),
                "Phenotype_Value": "{:.3f}".format(float(rr["Phenotype"])),
            })

    fig.suptitle("In-Sample Descriptive Allele Pyramiding Across 6 Key Agronomic Traits (Called Genotypes, 5-Fold Direction/Slope CV)",
                 fontsize=12.0, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(str(out_m4 / "Fig_Elite_Allele_Pyramiding_Accumulation.png"), dpi=300)
    fig.savefig(str(out_m4 / "Fig_Elite_Allele_Pyramiding_Accumulation.pdf"))
    plt.close(fig)

    # Composite multi-trait elite ratio across the 6 breeding traits (averaged over non-missing traits)
    ratio_cols = [c for c in pyramiding_scores.columns if "_EliteN(/" in c]
    comp_sum = np.zeros(len(pyramiding_scores), dtype=float)
    comp_cnt = np.zeros(len(pyramiding_scores), dtype=float)
    for rc in ratio_cols:
        tot = int(rc.split("(/")[1].rstrip(")"))
        if tot > 0:
            vals = pyramiding_scores[rc].to_numpy(dtype=float) / float(tot)
            ok = ~np.isnan(vals)
            comp_sum[ok] += vals[ok]
            comp_cnt[ok] += 1.0
    pyramiding_scores["Composite_N_Traits"] = comp_cnt.astype(int)
    pyramiding_scores["Composite_6Trait_Elite_Index"] = np.where(
        comp_cnt > 0, np.round(comp_sum / np.maximum(comp_cnt, 1.0), 4), np.nan
    )
    pyramiding_scores = pyramiding_scores.sort_values("Composite_6Trait_Elite_Index", ascending=False)
    pyramiding_scores.index.name = "Taxa"
    pyramiding_scores.to_csv(out_m4 / "Elite_Allele_Pyramiding_926Accessions.tsv", sep="\t")

    cols_tp = [
        "Breeding_Trait", "Target_Direction", "Rank", "Taxa", "品种名", "亚种", "Z编号",
        "Elite_Alleles_Carried", "Total_Independent_QTLs", "Phenotype_Value"
    ]
    with (out_m4 / "Top20_Elite_Breeding_Parents_Per_Trait.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols_tp, delimiter="\t")
        w.writeheader()
        for r in top_parents_rows:
            w.writerow(r)

    # Always refresh all six audit rows, including skipped traits.
    with (out_m4 / "Pyramiding_5Fold_CV_Audit.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cv_audit_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(cv_audit_rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-dir", default="/public/home/liuzhongpeng/population_snp/rice_gwas_946")
    ap.add_argument("--downstream-tag", default="no_bpea")
    ap.add_argument("--plink-bin", default="/public/home/liuzhongpeng/miniconda3/bin/plink")
    ap.add_argument("--gff3", default="/public/home/liuzhongpeng/population_snp/genome/msu7/msu.gff3")
    ap.add_argument("--sample-meta", default="/public/home/liuzhongpeng/population_snp/Phenotype_curation/output/sample_metadata_946.tsv")
    args = ap.parse_args()

    pipe = Path(args.pipeline_dir)
    tag = args.downstream_tag
    integ_dir = pipe / "output" / "Downstream_Integration" / tag
    s13_dir = pipe / "output" / "Stage13_Publication_Synthesis" / tag
    out_m3 = s13_dir / "03_Star_Locus_DeepDive_Panels"
    out_m4 = s13_dir / "04_Subpop_Evolution_and_Pyramiding"
    out_m3.mkdir(parents=True, exist_ok=True)
    out_m4.mkdir(parents=True, exist_ok=True)

    # Locate host plink if default not present
    plink_bin = args.plink_bin
    if not os.path.isfile(plink_bin):
        import shutil
        plink_bin = shutil.which("plink") or "/public/home/liuzhongpeng/miniconda3/envs/gwas_analysis/bin/plink"

    qc = json.loads((pipe / "output" / "Stage01_GenotypeQC" / "qc_metrics.json").read_text(encoding="utf-8"))
    bonf_p = float(qc["bonf_p"])

    known_hits = list(csv.DictReader((integ_dir / "01_Tier12_QTL_KnownGene_Hits.tsv").open(encoding="utf-8"), delimiter="\t"))
    novel_rows = list(csv.DictReader((integ_dir / "03_Novel_Star_Candidates_Ranked.tsv").open(encoding="utf-8"), delimiter="\t"))
    master_qtls = list(csv.DictReader((pipe / "output" / "ALL40_Master_QTL_Summary.{}.tsv".format(tag)).open(encoding="utf-8"), delimiter="\t"))
    tier12_qtls = [q for q in master_qtls if q.get("Evidence_Tier") in ("Tier 1", "Tier 2")]
    qtl_map = {(q["Trait"], q["QTL_ID"]): q for q in tier12_qtls}

    # Select 20 deep-dive targets: ALL 12 Pure-New-QTL Novel TierA + Top 8 Iconic Positive Controls
    deep_targets = []
    # 1. All Pure-New-QTL Novel_Star_TierA
    for r in novel_rows:
        if r["Priority_Class"] == "Novel_Star_TierA" and r["QTL_Has_Known_Gene"] == "No":
            q = qtl_map.get((r["Trait"], r["QTL_ID"]), {})
            if not q:
                continue
            deep_targets.append({
                "Trait": r["Trait"],
                "QTL_ID": r["QTL_ID"],
                "Evidence_Tier": r["Evidence_Tier"],
                "CHR": r["CHR"],
                "Gene_ID": r["Gene_ID"],
                "Gene_Start": r["Gene_Start"],
                "Gene_End": r["Gene_End"],
                "Rep_SNP": q["Rep_SNP"],
                "Rep_BP": q["Rep_BP"],
                "Is_Known": False,
                "Display_Label": r["Gene_ID"],
                "QK_Net_Contrast_P": r["QK_Net_Contrast_P"],
                "Major_Hap_Effect_Summary": r["Major_Hap_Effect_Summary"],
                "Short_Note": r["MSU7_Note"],
            })

    # 2. Top 8 diverse iconic trait-matched known positive controls
    seen_sym_pos = set()
    preferred_syms = ("GSE5", "FZP", "NAL1", "Ghd7", "qGW8", "sd1", "FC1", "OsIAGLU", "OsKS2", "OsSMAX1")
    for want in preferred_syms:
        if len(seen_sym_pos) >= 8:
            break
        for kh in known_hits:
            sym = short_symbol(kh["Known_Symbol"])
            if want in kh["Known_Symbol"] and kh["Evidence_Tier"] == "Tier 1" and want not in seen_sym_pos:
                q = qtl_map.get((kh["Trait"], kh["QTL_ID"]), {})
                if not q:
                    continue
                seen_sym_pos.add(want)
                deep_targets.append({
                    "Trait": kh["Trait"],
                    "QTL_ID": kh["QTL_ID"],
                    "Evidence_Tier": kh["Evidence_Tier"],
                    "CHR": kh["CHR"],
                    "Gene_ID": kh["MSUID"],
                    "Gene_Start": kh["Gene_Start"],
                    "Gene_End": kh["Gene_Stop"],
                    "Rep_SNP": q["Rep_SNP"],
                    "Rep_BP": q["Rep_BP"],
                    "Is_Known": True,
                    "Display_Label": sym,
                    "QK_Net_Contrast_P": kh.get("QK_Net_Contrast_P", "NA"),
                    "Major_Hap_Effect_Summary": "-",
                    "Short_Note": kh["Known_Symbol"],
                })
                break

    # Extract all needed SNPs in ONE single PLINK call
    all_needed_snps = [q["Rep_SNP"] for q in tier12_qtls] + [dt["Rep_SNP"] for dt in deep_targets]
    bfile_prefix = pipe / "output" / "Stage01_GenotypeQC" / "rice946.final_clean"
    tmp_plink_dir = s13_dir / "_tmp_plink"
    geno_df, snp_col_map, bim_alleles = extract_plink_genotypes(plink_bin, bfile_prefix, all_needed_snps, tmp_plink_dir)

    phe_df = pd.read_csv(pipe / "output" / "Stage02_Phenotype" / "traits.clean.tsv", sep="\t")
    meta_df = pd.read_csv(args.sample_meta, sep="\t")

    # Parse GFF3 once for all 20 deep-dive genes
    gff_info = parse_gff3_for_genes(args.gff3, [dt["Gene_ID"] for dt in deep_targets])

    # Render Module 3: 20 LocusZoom 3-panel deep-dive figures
    rendered_manifest = []
    for dt in deep_targets:
        pref = render_deepdive_panel(dt, pipe, tag, gff_info, phe_df, meta_df, geno_df, snp_col_map, bim_alleles, bonf_p, out_m3)
        rendered_manifest.append({
            "Panel_Prefix": pref,
            "Type": "Known_Positive_Control" if dt["Is_Known"] else "Pure_Novel_TierA",
            "Trait": dt["Trait"],
            "QTL_ID": dt["QTL_ID"],
            "Gene_ID": dt["Gene_ID"],
            "Label": dt["Display_Label"],
            "Rep_SNP": dt["Rep_SNP"],
            "PNG_Path": str(out_m3 / "{}.png".format(pref)),
            "PDF_Path": str(out_m3 / "{}.pdf".format(pref)),
        })
    with (out_m3 / "DeepDive_Panels_Manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["Panel_Prefix", "Type", "Trait", "QTL_ID", "Gene_ID", "Label", "Rep_SNP", "PNG_Path", "PDF_Path"], delimiter="\t")
        w.writeheader()
        w.writerows(rendered_manifest)
    print("[Stage13 Part2] Module 3 deep-dive panels rendered:", len(rendered_manifest))

    # Run Module 4: Subspecies differentiation + Elite pyramiding
    run_module4_subpop_and_pyramiding(pipe, tag, tier12_qtls, novel_rows, known_hits, phe_df, meta_df, geno_df, snp_col_map, bim_alleles, out_m4)
    print("[Stage13 Part2] Module 4 subspecies differentiation & elite pyramiding complete.")

    # Cleanup temp PLINK folder
    import shutil
    shutil.rmtree(str(tmp_plink_dir), ignore_errors=True)


if __name__ == "__main__":
    main()
