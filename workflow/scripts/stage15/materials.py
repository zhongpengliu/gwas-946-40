"""Summaries at BIM-oriented Tier 1/2 representatives. All selections are descriptive."""
import math

import numpy as np
import pandas as pd

from workflow.scripts.downstream.pyramiding import allele_frequencies, score_tables
from .style import GOLD, INK, PURPLE, RED, SLATE, TEAL, empty, fit_line, plt, save, write_tsv


def material_calls(samples, traits, panel, dosages):
    """Retain every sample including missing phenotypes, with genotype oriented to BIM A1."""
    if not samples.index.equals(traits.index):
        raise ValueError("Material and phenotype sample order differs")
    genotypes = {}
    for sid, values in dosages.items():
        i = panel.index(sid)
        a, b = panel.a1[i], panel.a2[i]
        labels = {2:f"{a}/{a}", 1:f"{a}/{b}", 0:f"{b}/{b}"}
        genotypes["GT:"+sid] = [labels.get(g,"NA") for g in values]
    return pd.concat([samples, traits.add_prefix("Trait:"), pd.DataFrame(genotypes,index=samples.index)],axis=1)


def representative_matrix(panel, qtls, samples):
    snps = list(dict.fromkeys(q["Rep_SNP"] for q in qtls))
    indices = [panel.index(s) for s in snps]
    # Internal column names must not collide with a phenotype or sample identifier.
    cols = [f"dosage:{i}" for i in indices]
    mapping = {s: (col, panel.a1[i]) for s, col, i in zip(snps, cols, indices)}
    matrix = pd.DataFrame(panel.dosages(indices).T, index=samples, columns=cols)
    return matrix, mapping


def plot_frequencies(rows, ind, jap, opts, folder):
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.set_title("A1 frequency at consensus markers", pad=15)
    if not rows:
        empty(ax, "No eligible Tier 1/2 markers with ≥20 called samples per subspecies")
        save(fig, folder/"Indica_Japonica_Allele_Frequency", opts)
        return
    classes = {"Indica_Japonica_Divergent": (RED, "Divergent", "D"),
               "Subgroup_Divergent": (RED, "Divergent", "D"),
               "Moderate_Subpop_Shift": (GOLD, "Moderate shift", "s"),
               "Within_Subpop_Polymorphic": (TEAL, "Polymorphic in both", "o"),
               "Rare_or_Subpop_Specific": (PURPLE, "Rare or group specific", "^")}
    x = np.linspace(0, 1, 100)
    ax.fill_between(x, np.maximum(x-.2, 0), np.minimum(x+.2, 1), color="#edf3f6")
    ax.plot(x, x, color=SLATE, lw=.9, ls="--")
    for key, (color, name, marker) in classes.items():
        group = [r for r in rows if r["Differentiation_Class"] == key]
        if group:
            ax.scatter([r["_f_ind"] for r in group], [r["_f_jap"] for r in group], marker=marker, s=39,
                       color=color, edgecolor="white", lw=.6, zorder=3, label=f"{name} ({len(group)})")
    marked = []
    for r in rows:
        start, end = r["_f_ind"], r["_f_jap"]
        if any(abs(start-a) < .26 and abs(end-b) < .09 for a, b in marked):
            continue
        symbol = r["Known_Gene_In_QTL"]
        if symbol in ("", "-"):
            symbol = r["QTL_ID"].removeprefix("QTL_")
        marked.append((start, end))
        ax.annotate(symbol[:18], xy=(start, end), xytext=(0, 7 if end < .93 else -13),
                    textcoords="offset points", ha="right" if start > .7 else "left", fontsize=8)
        if len(marked) >= 10:
            break
    lbl_a = rows[0].get("_group_a", "Indica")
    lbl_b = rows[0].get("_group_b", "Japonica")
    ax.set(xlim=(-.04, 1.04), ylim=(-.04, 1.04), xlabel=f"{lbl_a}    ·    n={len(ind)}",
           ylabel=f"{lbl_b}    ·    n={len(jap)}")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.115), ncol=2, fontsize=8)
    save(fig, folder/"Indica_Japonica_Allele_Frequency", opts)


def score_axis(ax, t, panels, result, atlas):
    label = f"{atlas.opts.traits.index(t)+1}  {t}" if len(t)>28 else t
    if t not in panels:
        fit_line(ax.set_title(label), ax.bbox.width*.97)
        empty(ax, result["Status"].replace("_", " ").capitalize())
        return
    score = panels[t]
    slope, intercept = score.slope, score.intercept
    agg = score.observations.groupby("n_fav")["y"].agg(["count", "mean", "sem"])
    agg = agg[agg["count"] >= 5]
    direction = atlas.direction(t)
    heading = ax.set_title(f"{label}   ·   {direction}", fontsize=9)
    fit_line(heading, ax.bbox.width*.97)
    loci = "locus" if score.n_loci == 1 else "loci"
    stats = f"{score.n_loci} {loci}     R² {score.correlation**2:.3f}     5-fold R² {result['CV5_Signed_R2']}"
    heading.set_text(heading.get_text()+"\n"+stats)
    if agg.empty:
        empty(ax, "No score groups with ≥5 observations")
        return
    x = agg.index.to_numpy()
    ax.errorbar(x, agg["mean"], yerr=agg["sem"], capsize=4, lw=1.6, marker="o",
                color=TEAL if direction != "lower" else RED)
    ax.plot(x, intercept+slope*x, color=SLATE, ls="--", lw=.9)
    for value, row in agg.iterrows():
        top = max(intercept+slope*value, row["mean"]+row["sem"])
        ax.annotate(f"n={int(row['count'])}", xy=(value, top), xytext=(0, 6),
                    ha="center", textcoords="offset points", fontsize=7.5, color=INK)
    ax.margins(x=.12, y=.24)
    ax.set_xticks(x)
    ax.grid(axis="y", color="#e5ebee")
    ax.set(xlabel="Rounded groups  ·  dashed fit uses continuous scores", ylabel="Phenotype mean ± SE")


def plot_scores(panels, audit, atlas, folder):
    data = {r["Trait"]: r for r in audit}
    opts = atlas.opts
    for first in range(0, len(opts.traits), 9):
        group = opts.traits[first:first+9]
        cols = 2 if len(group) in (2, 4) else min(3, len(group))
        nr = math.ceil(len(group)/cols)
        fig, axes = plt.subplots(nr, cols, squeeze=False, figsize=(5.45*cols, 4.1*nr))
        fig.subplots_adjust(wspace=.3, hspace=.57)
        for ax, t in zip(axes.flat, group):
            score_axis(ax, t, panels, data[t], atlas)
        for ax in axes.flat[len(group):]:
            ax.set_axis_off()
        save(fig, folder/f"Allele_Accumulation_{first//9+1:02d}", opts)


def score_columns(columns):
    # Match the standalone summary field only. Composite_Elite_Index is a valid trait.
    return ["Composite_Score" if key=="Composite_Elite_Index" else key.replace("_EliteN(/","_Score(/")
            for key in columns]


def summarize_materials(batch, atlas, panel, qtls, known, candidates, folder, workers):
    opts = atlas.opts
    geno, mapping = representative_matrix(panel, qtls, batch.samples)
    meta = atlas.samples.reset_index().rename(columns={"Name": "品种名", "Subspecies": "亚种", "Code": "Z编号"})
    diff_fields, freq, ind, jap = allele_frequencies(qtls, candidates, known, meta, geno, mapping)
    if "differentiation" in opts.plots:
        plot_frequencies(freq, ind, jap, opts, folder)
    if "differentiation" in opts.plots or "tables" in opts.plots:
        write_tsv(folder/"Subpop_Differentiation.tsv", diff_fields, freq)
    if not set(opts.plots) & {"tables", "pyramiding", "panels"}:
        return (diff_fields, freq), None, None

    targets = [(t, t, -1 if atlas.direction(t) == "lower" else 1) for t in opts.traits]
    scores, fields, top, audit, panels = score_tables(qtls, batch.values.reset_index(), meta, geno, mapping,
                                                     targets, batch.cfg["random_seed"], workers, batch.names)
    declared = {t: (atlas.direction(t) in ("higher", "lower")) for t in opts.traits}
    for r in audit:
        r["Direction"] = atlas.direction(r["Trait"])
        r["Direction_Declared"] = "Yes" if declared.get(r["Trait"], False) else "No"
    # Emit Top20 breeding parent selections ONLY for traits with an explicitly declared direction (higher/lower).
    filtered_top = []
    for r in top:
        tr = r["Breeding_Trait"]
        if not declared.get(tr, False):
            continue
        r["Target_Direction"] = atlas.direction(tr)
        filtered_top.append(r)
    names = {"Breeding_Trait": "Trait", "Elite_Alleles_Carried": "Rounded_Score",
             "Total_Independent_QTLs": "Spaced_Loci"}
    fields = [names.get(k, k) for k in fields]
    top = [{names.get(k, k): v for k, v in r.items()} for r in filtered_top]
    write_tsv(folder/"Top20_Accessions.tsv", fields, top)
    write_tsv(folder/"Pyramiding_5Fold_CV_Audit.tsv", list(audit[0]), audit)
    # Exclude undeclared-direction traits from Composite_Score so inverted traits never distort breeding ranks.
    declared_ratio_cols = [
        c for c in scores.columns
        if "_EliteN(/" in c and declared.get(c.split("_EliteN(/")[0], False)
    ]
    comp_sum = np.zeros(len(scores), dtype=float)
    comp_cnt = np.zeros(len(scores), dtype=float)
    for rc in declared_ratio_cols:
        tot = int(rc.split("(/")[1].rstrip(")"))
        if tot > 0:
            vals = scores[rc].to_numpy(dtype=float) / float(tot)
            ok = ~np.isnan(vals)
            comp_sum[ok] += vals[ok]
            comp_cnt[ok] += 1.0
    scores["Composite_N_Traits"] = comp_cnt.astype(int)
    scores["Composite_Elite_Index"] = np.where(
        comp_cnt > 0, np.round(comp_sum / np.maximum(comp_cnt, 1.0), 4), np.nan
    )
    if declared_ratio_cols:
        scores = scores.sort_values("Composite_Elite_Index", ascending=False)
    scores.columns = score_columns(scores.columns)
    if not scores.columns.is_unique:
        raise ValueError("Duplicate material summary columns")
    scores.to_csv(folder/"Allele_Scores_All.tsv", sep="\t", mode="x", na_rep="NA")
    if "pyramiding" in opts.plots:
        plot_scores(panels, audit, atlas, folder)
    return (diff_fields, freq), (fields, top), (panels, audit)
