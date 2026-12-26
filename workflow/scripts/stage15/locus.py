"""Local model maxima, LD on called genotypes, exon tracks and independent group summaries."""
import math

import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Rectangle
from scipy.stats import mannwhitneyu

from .genome import LENGTH, paired_ld
from .local_data import GENE_FIELDS, VARIANT_FIELDS, local_genes
from .manhattan import thresholds
from .style import (GOLD, LIGHT, MODEL, PURPLE, RED, SLATE, TEAL, boxes, display_p,
                    empty, plt, save, title)
from .workbook import workbook
from .transcripts import draw_transcripts


SEED_FIELDS = "Group Taxa Name Code Subspecies Subpop Value Lead_GT".split()
ALLELE_FIELDS = "Stratum Group N_A2A2 Mean_A2A2 N_A1A1 Mean_A1A1 MW_P Shown".split()
INDEX_FIELDS = """Trait QTL_ID Type CHR Requested_BP Left_BP Right_BP Model Lead_SNP Lead_BP Lead_P
Rep_SNP Anchor Local_Peak_SNP Local_Peak_BP Model_Peak_SNP Model_Peak_BP Peaks_Differ
Lead_In_QTL N_Markers Status Directory SnpEff_Source SnpEff_Coverage_50kb""".split()


def genotypes(meta, y, calls, a1, a2):
    data = meta.copy()
    data["Value"] = y
    data["Dosage_A1"] = calls
    data["Lead_GT"] = data.Dosage_A1.map({0.: f"{a2}/{a2}", 1.: f"{a1}/{a2}", 2.: f"{a1}/{a1}"})
    return data.reset_index()


def extremes(geno):
    homo = geno.loc[geno.Dosage_A1.isin([0, 2]) & geno.Value.notna()].sort_values(["Value", "Taxa"])
    n = min(15, len(homo)//2)
    return [dict(r, Group=group) for group, part in (("High", homo.tail(n).iloc[::-1]), ("Low", homo.head(n)))
            for r in part.to_dict("records")]


def contrasts(geno):
    observed = geno.loc[geno.Dosage_A1.isin([0, 2]) & geno.Value.notna()]
    rows, data = [], []
    strata = [("All", "All", observed)]
    for key in ("Subspecies", "Subpop"):
        strata += [(key, label, df) for label, df in observed.groupby(key) if label]
    for key, group, df in strata:
        vals = [df.loc[df.Dosage_A1 == val, "Value"].to_numpy() for val in (0, 2)]
        n, m = map(len, vals)
        p = mannwhitneyu(*vals, alternative="two-sided").pvalue if min(n, m) >= 2 else "NA"
        rows.append(dict(Stratum=key, Group=group, N_A2A2=n, N_A1A1=m, MW_P=p, Shown="No",
                         Mean_A2A2=vals[0].mean() if n else "NA", Mean_A1A1=vals[1].mean() if m else "NA"))
        data.append(vals)
    eligible = [i for i, v in enumerate(data) if min(map(len, v)) >= 4]
    pref_order = {"Indica": 0, "Japonica": 1}
    subspecies = sorted(
        [i for i in eligible if rows[i]["Stratum"] == "Subspecies"
         and rows[i]["Group"].lower() not in ("admixed", "unknown", "unassigned", "na")],
        key=lambda i: (pref_order.get(rows[i]["Group"], 2), -sum(map(len, data[i])), rows[i]["Group"]),
    )[:3]
    subpop = [i for i in eligible if rows[i]["Stratum"] == "Subpop" and rows[i]["Group"] != "Admixed"]
    selected = [0]+subspecies
    if subpop:
        selected.append(max(subpop, key=lambda i: sum(map(len, data[i]))))
    for i in selected:
        rows[i]["Shown"] = "Yes"
    return rows, [(rows[i], data[i]) for i in selected]


def allele_axes(left, right, selected, alleles, seed):
    a1, a2 = alleles
    names = [f"{a2}/{a2}", f"{a1}/{a1}"]
    row, values = selected[0]
    if all(len(v) for v in values):
        boxes(left, names, values, seed, [SLATE, TEAL])
        left.set_title(f"Panel homozygotes     MW P={display_p(row['MW_P'])}", fontsize=9)
        left.set_ylabel("Phenotype")
    else:
        empty(left, "Both homozygote groups required")
    if len(selected) < 2:
        empty(right, "No stratum has ≥4 calls per homozygote")
        return
    labels, arrays = [], []
    for r, pair in selected[1:]:
        labels.extend(names)
        arrays.extend(pair)
    boxes(right, labels, arrays, seed, [SLATE, TEAL])
    right.margins(y=.22)
    for i, (r, _) in enumerate(selected[1:]):
        right.text(1.5+2*i, .97, f"{r['Group']}   P={display_p(r['MW_P'])}",
                   transform=right.get_xaxis_transform(), fontsize=7.8, va="top", ha="center")
        if i:
            right.axvline(.5+2*i, lw=.6, color=LIGHT)
    right.set_title("Within groups    ·    Two-sided Mann–Whitney tests, unadjusted", fontsize=9)


def gene_axis(ax, genes, lead, variants, *, local=True, primary=False):
    if not genes:
        empty(ax, "No annotated genes in this interval")
        return
    positions = [v for g in genes for v in (g["Start"], g["End"])]
    if local:
        positions.append(lead)
    margin = max(500, .06*(max(positions)-min(positions)))
    ax.set_xlim((min(positions)-margin)/1000, (max(positions)+margin)/1000)
    ax.set_ylim(-.48, len(genes)-.2)
    if min(positions)-margin <= lead <= max(positions)+margin:
        ax.axvline(lead/1000, color=PURPLE, lw=1., ls="--")
    labels = []
    for y, g in enumerate(genes):
        symbol = g.get("Known_Symbol", "-")
        gid = g["Gene_ID"]
        labels.append(gid if symbol in ("", "-", gid) else f"{symbol[:16]}\n{gid}")
        lo, hi = g["Start"]/1000, g["End"]/1000
        forward = g["Strand"] == "+"
        color = TEAL if forward else SLATE
        ax.plot([lo, hi], [y, y], color=color, lw=1.25)
        ax.scatter([hi if forward else lo], [y], marker=">" if forward else "<", s=34, color=color)
        for left, right in g["primary_exons" if primary else "exons"]:
            ax.add_patch(Rectangle((left/1000, y-.13), (right-left+1)/1000, .26, facecolor=color, lw=0))
        for i, m in enumerate(variants.get(gid, [])):
            if primary and m["Transcript_Role"] != "Primary":
                continue
            if not g["Start"] <= m["BP"] <= g["End"]:
                continue
            x, height = m["BP"]/1000, y+.27+.115*(i % 2)
            col = RED if m["Impact"] == "HIGH" else GOLD
            ax.plot([x, x], [y+.07, height], lw=.8, color=col)
            ax.scatter(x, height, color=col, s=11, zorder=5)
    ax.set_yticks(range(len(genes)), labels, fontsize=7.5)
    ax.ticklabel_format(axis="x", useOffset=False)
    caption = "Primary transcript" if primary else "All annotated exons"
    if any(g.get("SnpEff_Coverage")!="FULL" for g in genes):
        caption += "  ·  Incomplete SnpEff coverage"
    ax.set_xlabel(f"Position (kb)    ·    {caption}    ·    Red pins HIGH, orange pins MODERATE", fontsize=8)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def local_ld(panel, idx, lead):
    ref = panel.dosages([lead])[0]
    ld, n = [], []
    for start in range(0, len(idx), 2000):
        r, count = paired_ld(ref, panel.dosages(idx[start:start+2000]))
        ld.extend(r)
        n.extend(count)
    return ref, np.array(ld), n


def regional(fig, ax, panel, scan, idx, lead, ld, left, right, qc, other, anchor):
    b, e = thresholds(qc)
    x = panel.bp[idx]/1e6
    y = -np.log10(scan.p[idx])
    norm = BoundaryNorm([0, .2, .4, .6, .8, 1.001], 5)
    cmap = ListedColormap(["#b5c7d7", "#4284b5", TEAL, "#f4a040", RED])
    order = np.argsort(np.nan_to_num(ld, nan=-1))
    dots = ax.scatter(x[order], y[order], c=ld[order], cmap=cmap, norm=norm, lw=0, s=15,
                      rasterized=True, zorder=2)
    unknown = ~np.isfinite(ld)
    if unknown.any():
        ax.scatter(x[unknown], y[unknown], marker="x", color=SLATE, lw=.8, s=12, label="LD unavailable")
    ax.scatter(panel.bp[lead]/1e6, -math.log10(scan.p[lead]), marker="D", s=63, color=PURPLE,
               edgecolor="white", label=f"LD anchor ({anchor})", zorder=4)
    if other is not None:
        label = "Model peak" if anchor == "local" else "Local peak"
        ax.scatter(panel.bp[other]/1e6, -math.log10(scan.p[other]), s=63, marker="*",
                   color=TEAL, edgecolor="white", label=label, zorder=5)
    ax.axhline(b, color=RED, ls="--", lw=.9, label="Bonferroni")
    ax.axhline(e, color=SLATE, ls=":", lw=1., label="M_eff")
    ax.set(xlim=(left/1e6, right/1e6), ylim=(0, max(b, y.max())*1.19), ylabel="−log₁₀(P)",
           xlabel=f"Chromosome {panel.chrom[lead]}  (Mb)")
    ax.set_title("Regional association and pairwise LD")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.0), ncol=5, fontsize=7.5)
    cb = fig.colorbar(dots, ax=ax, ticks=[0, .2, .4, .6, .8, 1], fraction=.036, pad=.015)
    cb.set_label("r² with LD anchor")


def locus_pack(job, seq, batch, atlas, panel, scan, evidence, genes, changes, root):
    t, opts = evidence.trait, atlas.opts
    c, center, kb, qid, badge = job.chrom, job.center, job.kb, job.qid, job.label
    lo, hi = max(1, center-1000*kb), min(LENGTH[c], center+1000*kb)
    idx = panel.region(c, lo, hi)
    idx = idx[np.isfinite(scan.p[idx])]
    best, local, model = job.peaks(panel.snp[idx], panel.bp[idx], scan.p[idx], opts.locus_anchor)
    info = dict(Trait=t, QTL_ID=qid or "NA", Type=badge, CHR=c, Requested_BP=center, Left_BP=lo, Right_BP=hi,
                Model=opts.model, N_Markers=len(idx), Status="NO_MARKER")
    if best is None:
        return info
    lead = idx[best]
    bp = int(panel.bp[lead])
    snp = panel.snp[lead]
    q = next((q for q in batch.master if q["Trait"] == t and q["QTL_ID"] == qid), {})
    differs = model is not None and model != local
    anchor = "local" if model is None else opts.locus_anchor
    other = idx[model if anchor == "local" else local] if differs else None
    folder = root/f"{seq:02d}_Chr{c}_{center}_{kb}kb"
    folder.mkdir(parents=True)
    info.update(Status="OK", Directory=folder.name, Lead_SNP=snp, Lead_BP=bp, Lead_P=scan.p[lead],
                Rep_SNP=q.get("Rep_SNP", "NA"), Anchor=anchor, Local_Peak_SNP=panel.snp[idx[local]],
                Local_Peak_BP=int(panel.bp[idx[local]]), Model_Peak_SNP=job.model_snp or "NA",
                Model_Peak_BP=center if job.model_snp else "NA", Peaks_Differ=differs if job.model_snp else "NA",
                Lead_In_QTL=(int(q["Start"]) <= bp <= int(q["End"])) if q else "NA")
    calls, ld, n = local_ld(panel, idx, lead)
    frame = pd.DataFrame(dict(SNP=panel.snp[idx], CHR=c, BP=panel.bp[idx], A1=panel.a1[idx], A2=panel.a2[idx],
                              P=scan.p[idx], R2=ld, N_Paired=n))
    frame.to_csv(folder/"LD_and_Association.tsv", sep="\t", index=False, na_rep="NA", mode="x")
    alleles = panel.a1[lead], panel.a2[lead]
    geno = genotypes(atlas.samples, batch.values[t], calls, *alleles)
    group_rows, selected = contrasts(geno)
    nearby = local_genes(genes, c, bp, atlas)
    featured = [r for r in nearby if r["Role"] == "Gene_track"]
    info.update(SnpEff_Source=changes.source, SnpEff_Coverage_50kb=changes.status(c,bp-50000,bp+50000))
    changes = changes.annotate(nearby, bp)
    vrows = [m for g in nearby for m in changes.get(g["Gene_ID"], [])]
    workbook(folder/"Locus_Genes_and_ExtremeSeeds.xlsx", [
        ("01_Local_Genes_50kb", GENE_FIELDS, nearby), ("02_Extreme_High_Low_Seeds", SEED_FIELDS, extremes(geno)),
        ("03_Homozygotes", ALLELE_FIELDS, group_rows), ("04_SnpEff", VARIANT_FIELDS, vrows),
        ("05_Locus", INDEX_FIELDS, [info])])
    fig = plt.figure(figsize=(12.4, 9.8))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.4, .88, 1.12], width_ratios=[1, 1.95],
                          left=.12, right=.97, top=.873, bottom=.078, hspace=.53, wspace=.23)
    location = "    ·    LD anchor outside QTL" if info["Lead_In_QTL"] is False else ""
    note = f"{MODEL[opts.model]}     LD {snp}    P={scan.p[lead]:.4g}     Rep {info['Rep_SNP']}"
    if differs:
        note += f"     {'Model' if anchor == 'local' else 'Local'} peak {panel.snp[other]}"
    title(fig, f"{t}    |    Chr{c} · {bp:,} bp    |    {badge}{location}", note)
    regional(fig, fig.add_subplot(gs[0, :]), panel, scan, idx, lead, ld, lo, hi, batch.qc, other, anchor)
    genes_ax = fig.add_subplot(gs[1, :])
    genes_ax.set_title("Nearest gene models within 50 kb of the peak")
    gene_axis(genes_ax, featured, bp, changes, primary=opts.transcript_view=="primary")
    allele_axes(fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1]), selected, alleles, batch.cfg["random_seed"])
    save(fig, folder/"Fig_Locus_DeepDive", opts)
    draw_transcripts(featured, changes, t, snp, folder, opts)
    return info
