"""Descriptive phenotype panels and Tier 1/2 intervals shared by selected trait columns."""
import math

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

from workflow.scripts.downstream.shared_regions import summarize_anchor
from .peaks import p_order
from .genome import CENTER, OFFSET, span
from .style import RED, GOLD, SLATE, TEAL, boxes, display_p, empty, fit_line, plt, save, title, write_tsv


REGION_COLUMNS = """Hotspot_ID CHR Start End N_QTLs N_Traits Traits_Raw N_Trait_Families Trait_Families
Anchor_SNP Anchor_BP Best_Min_P Known_Genes_In_Hotspot Novel_Star_TierA_In_Hotspot
Span_kb N_Tier1_QTLs N_Categories Categories""".split()
EFFECT_COLUMNS = """Hotspot_ID CHR Anchor_SNP Effect_Allele_A1 N_Traits Pleiotropy_Pattern
Positive_BETA_Traits Negative_BETA_Traits Known_Genes_In_Hotspot Novel_Star_TierA_In_Hotspot
Full_Effect_Details N_Valid_Traits N_Supported_Traits N_Trait_Families Trait_Families
N_Planned_Tests Bonferroni_Cutoff Scope""".split()


def group_panels(axes, batch, atlas, t):
    y = batch.values[t].dropna()
    seed = batch.cfg["random_seed"]+batch.names.index(t)
    keys = ["Subspecies", "Subpop"] if atlas.has_subspecies else ["Subpop"]
    ax = axes[0]
    ax.hist(y, bins=28, color=SLATE, ec="white", lw=.6)
    ax.axvline(y.mean(), ls="--", lw=1.4, color=RED)
    ax.axvline(y.median(), ls=":", lw=1.6, color=TEAL)
    ax.set_title(f"Mean {y.mean():.3g} (red)    Median {y.median():.3g} (teal)", fontsize=9)
    ax.set(xlabel="Phenotype", ylabel="Accessions")
    rows = []
    for ax, key in zip(axes[1:], keys):
        groups = atlas.samples.loc[y.index, key]
        labels = sorted((g for g in groups.unique() if g), key=lambda g: (g == "Admixed", g))
        vectors = [y[groups == g].to_numpy() for g in labels]
        test, p = "Not estimable", None
        eligible = [g.lower() not in ("admixed", "unknown", "unassigned", "na") and len(v) >= 2 if key == "Subspecies"
                    else len(v) >= 3 for g, v in zip(labels, vectors)]
        ok = [v for v, use in zip(vectors, eligible) if use]
        if len(ok) >= 2 and np.ptp(np.concatenate(ok)) > 0:
            if key == "Subspecies" and len(ok) == 2:
                test, p = "Mann–Whitney", stats.mannwhitneyu(*ok, alternative="two-sided").pvalue
            else:
                test, p = "Kruskal–Wallis", stats.kruskal(*ok).pvalue
        shown = [(g,v) for g, v in zip(labels, vectors) if key == "Subspecies" or len(v) >= 3]
        if shown:
            boxes(ax, [g for g,v in shown], [v for g,v in shown], seed)
            ax.set_title(f"{'Subspecies' if key == 'Subspecies' else 'ADMIXTURE'}    {test}   P={display_p(p)}", fontsize=9)
            ax.set_ylabel("Phenotype")
        else:
            empty(ax, "Group labels unavailable for observed samples")
        for g, v, use in zip(labels, vectors, eligible):
            rows.append(dict(Trait=t, Stratum=key, Group=g, N=len(v), Mean=v.mean(), Median=np.median(v),
                             Test=test, In_Test="Yes" if use and p is not None else "No",
                             Unadjusted_P=p if p is not None else "NA"))
    return rows


def phenotype(batch, atlas, t, dest):
    ncols = 3 if atlas.has_subspecies else 2
    fig, axes = plt.subplots(1, ncols, figsize=(5*ncols, 4.65))
    fig.subplots_adjust(left=.055, right=.985, top=.77, bottom=.19, wspace=.29)
    n = batch.values[t].count()
    title(fig, atlas.title(t), f"{n:,} measured of {len(batch.samples):,} accessions    ·    "
          "Unadjusted comparisons    ·    Points show individual accessions")
    rows = group_panels(axes, batch, atlas, t)
    folder = dest/"01_Phenotype"/t
    write_tsv(folder/"Group_Summary.tsv", "Trait Stratum Group N Mean Median Test In_Test Unadjusted_P".split(), rows)
    save(fig, folder/f"{t}_Phenotype_Subpop", atlas.opts)


def phenotype_grid(batch, atlas, dest):
    ncols = 3 if atlas.has_subspecies else 2
    names = atlas.opts.traits
    for start in range(0, len(names), 4):
        traits = names[start:start+4]
        fig, axes = plt.subplots(len(traits), ncols, squeeze=False, figsize=(5*ncols, 4.2*len(traits)))
        fig.subplots_adjust(left=.06, right=.985, top=1-.25/len(traits),
                            bottom=.19/len(traits), wspace=.28, hspace=.83)
        for t, line in zip(traits, axes):
            group_panels(line, batch, atlas, t)
            heading = line[0].text(0, 1.26, f"{t}     n={batch.values[t].count()}",
                                   transform=line[0].transAxes, weight="bold", fontsize=12)
            fit_line(heading, fig.bbox.width*.91)
        save(fig, dest/"01_Phenotype"/f"Phenotype_Grid_{start//4+1:02d}", atlas.opts)


def correlations(data):
    observed = data.notna().astype(int)
    return data.corr(method="pearson", min_periods=2), observed.T @ observed


def heatmap(frame, stem, opts, heading, label, limit, marks=None):
    """Small panels show numeric values. Paginate large sets without dropping cross-page cells."""
    if frame.empty:
        fig, ax = plt.subplots(figsize=(8, 2.1))
        ax.set_title(heading)
        empty(ax, "No shared Tier 1/2 regions in this selection")
        save(fig, stem, opts)
        return
    m, n = frame.shape
    for i in range(0, m, 36):
        for j in range(0, n, 36):
            part = frame.iloc[i:i+36, j:j+36]
            h, w = part.shape
            fig, ax = plt.subplots(figsize=(max(6.1, w*.34+3), max(3, h*.33+1.6)))
            cmap = plt.get_cmap("RdBu_r").with_extremes(bad="#e5e9ec")
            im = ax.imshow(part.to_numpy(), cmap=cmap, vmin=-limit, vmax=limit, aspect="auto",
                           interpolation="nearest")
            ax.set_xticks(np.arange(w), part.columns, rotation=52 if w <= 10 else 90, ha="right", fontsize=8)
            ax.set_yticks(np.arange(h), part.index, fontsize=8)
            if w <= 10 and h <= 18:
                for (a, b), v in np.ndenumerate(part.to_numpy()):
                    text = f"{v:.2f}" if np.isfinite(v) else "NA"
                    if marks is not None and marks.iloc[i+a, j+b]:
                        text += "*"
                    ax.text(b, a, text, ha="center", va="center", fontsize=8,
                            color="white" if abs(v) > .6*limit else "#203446")
            elif marks is not None:
                yy, xx = np.where(marks.iloc[i:i+h, j:j+w])
                ax.scatter(xx, yy, marker="*", color="black", edgecolors="white", lw=.5, s=32)
            ax.set_title(heading, pad=13)
            fig.colorbar(im, ax=ax, fraction=.035, pad=.03).set_label(label, fontsize=8)
            suffix = f"_{i//36+1}_{j//36+1}" if max(n, m) > 36 else ""
            save(fig, stem.parent/(stem.name+suffix), opts)


def phenotype_matrix(batch, opts, dest):
    corr, n = correlations(batch.values[opts.traits])
    dest.mkdir(parents=True, exist_ok=True)
    # An input trait can itself be named Trait. A leading underscore is reserved in input names.
    row_name = "_Trait" if "Trait" in opts.traits else "Trait"
    for frame, name in ((corr, "Corr"), (n, "N")):
        frame.to_csv(dest/f"Phenotype_Pearson_{name}.tsv", sep="\t", na_rep="NA", index_label=row_name, mode="x")
    heatmap(corr, dest/"Phenotype_Correlation", opts, "Phenotype correlations    ·    Pairwise complete",
            "Pearson r", 1.)


def shared_regions(qtls, family):
    clusters = []
    for q in sorted(qtls, key=lambda q: (int(q["CHR"]), int(q["Start"]), int(q["End"]))):
        c, lo, hi = int(q["CHR"]), int(q["Start"]), int(q["End"])
        if not clusters or clusters[-1][0] != c or lo > clusters[-1][2]+100_000:
            clusters.append([c, lo, hi, [q]])
        else:
            clusters[-1][2] = max(hi, clusters[-1][2])
            clusters[-1][3].append(q)
    records = []
    for c, lo, hi, items in clusters:
        traits = list(dict.fromkeys(q["Trait"] for q in items))
        families = list(dict.fromkeys(map(family, traits)))
        if len(traits) < 2:
            continue
        top = min(items, key=lambda q: (p_order(q["Min_P"]), q["Rep_SNP"], int(q["Rep_BP"])))
        records.append(dict(Hotspot_ID=f"H{len(records)+1:02d}", CHR=c, Start=lo, End=hi, N_QTLs=len(items),
                            N_Traits=len(traits), Traits_Raw="; ".join(traits), N_Trait_Families=len(families),
                            Trait_Families="; ".join(families), Anchor_SNP=top["Rep_SNP"], Anchor_BP=top["Rep_BP"],
                            Best_Min_P=top["Min_P"], Known_Genes_In_Hotspot="NA", Novel_Star_TierA_In_Hotspot="NA"))
    return records


def label_regions(ax, regions, group):
    # Show at most fourteen labels per page. The table retains every shared interval.
    visible = [h for h in regions if set(h["Traits_Raw"].split("; ")) & set(group)]
    top = sorted(visible, key=lambda h: (-h["N_Traits"], p_order(h["Best_Min_P"])))[:14]
    if len(visible) > 14:
        top = [h for h in top if h["N_Traits"] >= 4]
    for h in visible:
        gx = OFFSET[h["CHR"]]
        ax.axvspan(gx+h["Start"], gx+h["End"], color=TEAL, alpha=.28, zorder=1, lw=1.)
    last = [-.15, -.15]
    for i, h in enumerate(sorted(top, key=lambda x: (x["CHR"], x["Start"]))):
        center = (OFFSET[h["CHR"]] + (h["Start"]+h["End"])/2)/span()
        lane = i % 2
        later = (len(top)-1-i)//2
        x = min(max(.063, center, last[lane]+.14), .937-later*.14)
        last[lane] = x
        gene = h["Known_Genes_In_Hotspot"].split("; ")[0]
        if gene in ("", "-", "NA"):
            gene = "Chr"+str(h["CHR"])
        label = f"{h['Hotspot_ID']} · {gene[:12]} ({h['N_Traits']})"
        y = 1+(13+lane*18)*ax.figure.dpi/(72*ax.get_window_extent().height)
        ax.annotate(label, (center, 1.), xycoords="axes fraction", xytext=(x, y),
                    textcoords="axes fraction", ha="center", va="bottom", fontsize=7.4, color=TEAL,
                    arrowprops=dict(arrowstyle="-", lw=.7, color=TEAL), annotation_clip=False)


def landscape(regions, qtls, atlas, dest):
    opts = atlas.opts
    categories = {t: atlas.meta.get(t, {}).get("Category", "") for t in opts.traits}
    category_order = list(dict.fromkeys(categories.values()))
    names = sorted(opts.traits, key=lambda t: category_order.index(categories[t]))
    for page in range(0, len(names), 45):
        group = names[page:page+45]
        height = max(3.5, len(group)*.31+2.1)
        fig, ax = plt.subplots(figsize=(15, height))
        fig.subplots_adjust(left=.125, right=.89, top=1-1.29/height, bottom=.48/height)
        fig.text(.125, 1-.15/height, "Consensus loci and shared regions", va="top",
                 weight="bold", fontsize=12)
        for i in range(0, len(group), 2):
            ax.axhspan(i-.5, i+.5, color="#f3f6f8", lw=0, zorder=0)
        label_regions(ax, regions, group)
        for category in category_order:
            rows = [i for i,t in enumerate(group) if categories[t] == category]
            if rows and category:
                if min(rows):
                    ax.axhline(min(rows)-.5, color=SLATE, lw=.6, alpha=.55)
                ax.text(1.01, np.mean(rows), category, transform=ax.get_yaxis_transform(),
                        va="center", weight="bold", fontsize=8, color=SLATE)
        for q in qtls:
            if q["Trait"] not in group:
                continue
            one = q["Evidence_Tier"] == "Tier 1"
            x = OFFSET[int(q["CHR"])]+int(q["Rep_BP"])
            y = group.index(q["Trait"])
            ax.scatter(x, y, marker="*" if one else "D", s=100 if one else 30, color=RED if one else GOLD,
                       edgecolor="white", lw=.5, zorder=3 if one else 2)
        ax.set_xticks(CENTER, [f"Chr{c}" for c in range(1, 13)], weight="bold")
        ax.set_yticks(range(len(group)), group, fontsize=8.5)
        ax.set(xlim=(0, span()), ylim=(len(group)-.5, -.5))
        fig.legend(handles=[Line2D([], [], color=RED, lw=0, marker="*", ms=10, label="Tier 1"),
                           Line2D([], [], color=GOLD, lw=0, marker="D", label="Tier 2"),
                           Line2D([], [], color=TEAL, lw=5, alpha=.45, label="Shared interval")],
                  loc="upper right", bbox_to_anchor=(.9, 1-.05/height), ncol=3)
        save(fig, dest/f"Phenome_Landscape_{page//45+1:02d}", opts)


def anchor_values(regions, panel, scan, t):
    records = {}
    for h in regions:
        snp = h["Anchor_SNP"]
        i = panel.index(snp, h["CHR"], h["Anchor_BP"])
        a = panel.a1[i], panel.a2[i]
        status, summary = "MISSING", None
        if np.isfinite(scan.p[i]):
            status = "INVALID_STATISTIC"
            b, se = scan.beta[i], scan.se[i]
            if np.isfinite(se) and se > 0 and math.isfinite(b/se):
                status, summary = "ALIGNED", (b, se, scan.p[i], b/se)
        records[t, snp] = ((str(h["CHR"]), str(h["Anchor_BP"]), a), (status, summary))
    return records


def effect_tables(regions, anchors, opts, dest):
    # Same planned tests and supported-direction definition as the standalone rMVP analysis.
    n_tests = sum(h["N_Traits"] for h in regions)
    effects = {k: v[1] for k, v in anchors.items()}
    rows, details = [], []
    z = pd.DataFrame(index=[h["Hotspot_ID"] for h in regions], columns=opts.traits, dtype=float)
    stars = pd.DataFrame(False, index=z.index, columns=z.columns)
    for h in regions:
        traits = h["Traits_Raw"].split("; ")
        sid = h["Anchor_SNP"]
        ref = anchors[traits[0], sid][0]
        rows.append(summarize_anchor(h, traits, sid, ref, effects, n_tests))
        for t in opts.traits:
            status, result = effects[t, sid]
            b, se, p, value = result if result else ("NA",)*4
            tested = t in traits
            supported = bool(tested and result and p <= .05/n_tests and b != 0)
            if result:
                z.loc[h["Hotspot_ID"], t] = value
                stars.loc[h["Hotspot_ID"], t] = supported
            details.append(dict(Hotspot_ID=h["Hotspot_ID"], Trait=t, Anchor_SNP=sid, A1=ref[2][0],
                                BETA=b, SE=se, P=p, Z=value, Status=status, Planned=tested, Supported=supported))
    if "effects" in opts.plots:
        write_tsv(dest/"Anchor_Effects.tsv", "Hotspot_ID Trait Anchor_SNP A1 BETA SE P Z Status Planned Supported".split(),
                  details)
        write_tsv(dest/"Shared_Directions.tsv", EFFECT_COLUMNS, rows)
        heatmap(z, dest/"Effect_Directions", opts, "rMVP MLM    ·    BIM A1 effects at shared anchors",
                "Z   (scale ±6)    * supported", 6, stars)
    return rows
