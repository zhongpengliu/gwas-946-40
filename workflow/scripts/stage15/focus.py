"""QTL-centred fine-mapping panels linked to the representative genotype, not the model peak."""
import math

import numpy as np

from .annotations import short_symbol
from .genome import LENGTH
from .local_data import (GENE_FIELDS, VARIANT_FIELDS, gene_models, posterior,
                         target_loci)
from .locus import (ALLELE_FIELDS, INDEX_FIELDS, allele_axes, contrasts, gene_axis, genotypes,
                    locus_pack)
from .manhattan import thresholds
from .style import GOLD, MODEL, PURPLE, RED, SLATE, TEAL, display_p, empty, plt, save, title, write_tsv
from .workbook import workbook
from .transcripts import draw_transcripts


PIP_FIELDS = "window QTL_ID SNP CHR POS PIP cs_id converged Effect_Allele Other_Allele SuSiE_Input".split()


def local_association(ax, posterior_ax, panel, scan, q, idx, points, mode, qc):
    x = panel.bp[idx]/1e6
    y = -np.log10(scan.p[idx])
    best_pip = {}
    for r in points:
        snp = r["SNP"]
        best_pip[snp] = max(best_pip.get(snp, 0), float(r["PIP"]))
    pips = np.array([best_pip.get(snp, np.nan) for snp in panel.snp[idx]])
    groups = [(~np.isfinite(pips), "#bdc6ce", "No PIP", 4),
              (pips < .05, SLATE, "PIP < 0.05", 8), ((pips >= .05) & (pips < .5), GOLD, "0.05–0.5", 21),
              (pips >= .5, RED, "≥0.5", 34)]
    for mask, color, name, area in groups:
        if mask.any():
            ax.scatter(x[mask], y[mask], s=area, color=color, label=name, lw=0, alpha=.78, rasterized=True)
    rep = panel.index(q["Rep_SNP"], q["CHR"], q["Rep_BP"])
    if np.isfinite(scan.p[rep]):
        ax.scatter(panel.bp[rep]/1e6, -math.log10(scan.p[rep]), color=PURPLE, marker="D", edgecolor="white",
                   lw=.8, s=63, zorder=6, label="Representative")
    b, e = thresholds(qc)
    ax.axhline(b, ls="--", color=RED, lw=.9)
    ax.axhline(e, ls=":", color=SLATE, lw=.9)
    ax.set(ylabel="−log₁₀(P)", ylim=(0, max(b, y.max(initial=0))*1.15))
    ax.tick_params(labelbottom=False)
    ax.set_title(f"Association    ·    SuSiE {mode}")
    if len(idx):
        ax.legend(loc="lower right", bbox_to_anchor=(1., 1.002), ncol=5, fontsize=8, handletextpad=.2)
    else:
        ax.text(.5, .5, "No tested marker in this window", transform=ax.transAxes, ha="center")
    if points:
        raw = np.array([float(p["PIP"]) for p in points])
        pos = np.array([int(p["POS"])/1e6 for p in points])
        cs = np.array([p["cs_id"].startswith("CS") for p in points])
        posterior_ax.scatter(pos[~cs], raw[~cs], color=TEAL, lw=0, s=10, alpha=.63, rasterized=True)
        if cs.any():
            posterior_ax.scatter(pos[cs], raw[cs], color=RED, s=24, marker="^", lw=0, label="Credible set")
            posterior_ax.legend(loc="upper right", fontsize=8)
        posterior_ax.set_ylim(-.035, 1.05)
    else:
        posterior_ax.text(.5, .5, "No converged posterior in this QTL", ha="center",
                          transform=posterior_ax.transAxes)
    for a in (ax, posterior_ax):
        a.axvline(panel.bp[rep]/1e6, color=PURPLE, lw=.8, ls="--")
        a.axvspan(int(q["Start"])/1e6, int(q["End"])/1e6, color=TEAL, alpha=.06, lw=0)
    posterior_ax.set(xlabel=f"Chromosome {q['CHR']}  (Mb)", ylabel="PIP")


def haplotypes(ax, candidates, rows):
    labels = []
    for j, r in enumerate(candidates):
        haps = [h for h in rows if h["Gene_ID"] == r["Gene_ID"] and h["Subpop_Stratum"] == "All"
                and h["Hap_Group"].startswith("Hap_") and int(h["N"]) >= 2]
        haps = sorted(haps, key=lambda h: -int(h["N"]))[:5]
        if not haps:
            continue
        x = np.arange(len(labels), len(labels)+len(haps))
        y = [float(h["Mean_Trait"]) for h in haps]
        err = [float(h["SD_Trait"])/math.sqrt(int(h["N"])) for h in haps]
        col = (TEAL, GOLD, PURPLE)[j % 3]
        ax.errorbar(x, y, yerr=err, fmt="o", capsize=3.5, lw=1.3, color=col)
        ax.text(x.mean(), .97, f"{r['Gene_ID']}\nQ+K {display_p(r['QK_Net_Contrast_P'])}    "
                f"BH {display_p(r['BH_Planned'])}", transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=7.6, color=col)
        labels.extend(f"{v['Hap_Group'].removeprefix('Hap_')}\nn={v['N']}" for v in haps)
        if j != len(candidates)-1:
            labels.append("")
    if not any(labels):
        empty(ax, "No typed haplotype with at least two observations")
        return
    ax.set_xticks(range(len(labels)), labels, fontsize=7)
    ax.set_xlim(-.86, len(labels)-.14)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi+(hi-lo)*.52)
    ax.set_ylabel("Mean ± SE")
    ax.set_title("Largest typed haplotypes per selected gene    ·    BH uses the planned study family", fontsize=9)
    ax.grid(axis="y", lw=.5, color="#e1e7ed")


def gene_pack(q, batch, atlas, panel, scan, ev, points, models, changes, folder):
    qid, t = q["QTL_ID"], q["Trait"]
    rep = panel.index(q["Rep_SNP"], q["CHR"], q["Rep_BP"])
    c, bp = int(q["CHR"]), int(q["Rep_BP"])
    candidates = [r for r in ev.candidates if r["QTL_ID"] == qid]
    known = [r for r in ev.known if r["QTL_ID"] == qid]
    track_ids = [r["Gene_ID"] for r in candidates]
    controls = sorted(known, key=lambda r: (r["Trait_Category_Match"] != "Yes",
                      float(r["Distance_kb"]) if r["Distance_kb"] != "NA" else math.inf))
    extra = next((r["MSUID"] for r in controls if r["MSUID"] not in track_ids and r["MSUID"] in models), None)
    if extra:
        track_ids.append(extra)
    genes = []
    for gid in track_ids:
        if gid not in models or models[gid]["CHR"] != c:
            raise ValueError(f"Missing MSU7 gene for {t} {qid} {gid}")
        g = models[gid]
        symbol = short_symbol(atlas.known[gid]) if gid in atlas.known else "-"
        genes.append(dict(g, Known_Symbol=symbol, Role="Catalog" if gid == extra else "Stage13",
                          Dist_to_Lead_kb=max(0, g["Start"]-bp, bp-g["End"])/1000))
    for r in candidates:
        g = models[r["Gene_ID"]]
        if (int(r["Start"]), int(r["End"])) != (g["Start"], g["End"]):
            raise ValueError(f"Stage11 and reference coordinates differ for {r['Gene_ID']}")
    lo = max(1, min([bp, int(q["Start"])]+[g["Start"] for g in genes])-200_000)
    hi = min(LENGTH[c], max([bp, int(q["End"])]+[g["End"] for g in genes])+200_000)
    idx = panel.region(c, lo, hi)
    idx = idx[np.isfinite(scan.p[idx])]
    alleles = panel.a1[rep], panel.a2[rep]
    geno = genotypes(atlas.samples, batch.values[t], panel.dosages([rep])[0], *alleles)
    rows, selected = contrasts(geno)
    hap = [r for r in ev.haps if r["QTL_ID"] == qid]
    changes = changes.annotate(genes, bp)
    annotations = [m for gid in track_ids for m in changes.get(gid, [])]
    write_tsv(folder/"Window_PIP.tsv", PIP_FIELDS, points)
    workbook(folder/"Gene_Evidence.xlsx", [
        ("Genes", GENE_FIELDS, genes), ("SnpEff", VARIANT_FIELDS, annotations),
        ("Homozygotes", ALLELE_FIELDS, rows), ("Haplotypes", ev.hap_fields, hap),
        ("Conditional", ev.pair_fields, [r for r in ev.pairs if r["QTL_ID"] == qid])])
    fig = plt.figure(figsize=(12.8, 14.5))
    gs = fig.add_gridspec(5, 2, left=.125, right=.98, top=.905, bottom=.058,
                          hspace=.58, wspace=.23, height_ratios=[1.12, .56, 1.04, 1.06, 1.05],
                          width_ratios=[1, 1.95])
    title(fig, f"{t}    |    {qid}    |    {q['Evidence_Tier']}",
          f"{MODEL[atlas.opts.model]}    ·    Rep {q['Rep_SNP']}    ·    {q['QC_Flag']}    ·    "
          f"{len(candidates)} selected genes    ·    {len(points):,} window–marker posteriors")
    top = fig.add_subplot(gs[0, :])
    post = fig.add_subplot(gs[1, :], sharex=top)
    local_association(top, post, panel, scan, q, idx, points, batch.mode, batch.qc)
    top.set_xlim(lo/1e6, hi/1e6)
    ax = fig.add_subplot(gs[2, :])
    ax.set_title("Selected genes and nearest additional catalog match    ·    Gene-scale view", fontsize=9)
    gene_axis(ax, genes, bp, changes, local=False, primary=atlas.opts.transcript_view=="primary")
    allele_axes(fig.add_subplot(gs[3, 0]), fig.add_subplot(gs[3, 1]), selected, alleles, batch.cfg["random_seed"])
    haplotypes(fig.add_subplot(gs[4, :]), candidates, hap)
    save(fig, folder/"FineMapping_and_Haplotypes", atlas.opts)
    draw_transcripts(genes, changes, t, q["Rep_SNP"], folder, atlas.opts)


def draw_regions(batch, atlas, ev, qtls, panel, scan, peaks, changes, dest):
    opts, t = atlas.opts, ev.trait
    targets = target_loci(t, peaks, opts) if "locus" in opts.plots else []
    deep = qtls if "gene" in opts.plots else []
    windows = [(j.chrom, j.center-j.kb*1000-50_000, j.center+j.kb*1000+50_000) for j in targets]
    windows += [(int(q["CHR"]), int(q["Start"])-200_000, int(q["End"])+200_000) for q in deep]
    models = gene_models(batch.cfg["input"]["ref_gff3"], windows, chrom_map=batch.chrom_map) if windows else {}
    if "locus" in opts.plots:
        root = dest/"05_Locus_DeepDive_Packs"/t
        rows = [locus_pack(job, i, batch, atlas, panel, scan, ev, models, changes, root)
                for i, job in enumerate(targets, 1)]
        write_tsv(root/"Loci.tsv", INDEX_FIELDS, rows)
    if "gene" in opts.plots:
        pips, _ = posterior(batch, t, panel)
        root = dest/"06_FineMapping_and_Genes"/t
        for i, q in enumerate(deep, 1):
            qid = q["QTL_ID"]
            folder = root/f"{i:02d}_Chr{q['CHR']}_{q['Rep_BP']}"
            gene_pack(q, batch, atlas, panel, scan, ev, pips[qid], models, changes, folder)
        write_tsv(root/"QTL_Index.tsv", ["QTL_ID", "Evidence_Tier", "Rep_SNP", "Rep_BP", "N_PIP", "Directory"],
                  [dict(q, N_PIP=len(pips[q["QTL_ID"]]), Directory=f"{i:02d}_Chr{q['CHR']}_{q['Rep_BP']}")
                   for i, q in enumerate(deep, 1)])
