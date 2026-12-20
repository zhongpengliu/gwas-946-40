"""Tier stability, observed peak support and conditional tests. No new pass/fail cutoff."""
from collections import defaultdict
import math

import numpy as np
import pandas as pd

from .manhattan import thresholds
from .peaks import include
from .style import GOLD, INK, RED, SLATE, TEAL, empty, plt, save, write_tsv


BEST_FIELDS = "Best_LMM Best_LMM_Peak Best_LMM_mlogP Best_LMM_n_SNPs_1e5".split()


def peak_audit(regions, peaks):
    by_region = defaultdict(list)
    for r in peaks:
        if r["Status"] == "OK":
            by_region[r["Trait"], r["QTL_ID"]].append(r)
    output = []
    for r in regions:
        values = by_region[r["Trait"], r["QTL_ID"]]
        if not values:
            output.append(dict(r, **dict.fromkeys(BEST_FIELDS, "NA")))
            continue
        best = min(values, key=lambda p: (-p["Model_Peak_mlogP"], p["Model"]))
        output.append(dict(r, Best_LMM=best["Model"], Best_LMM_Peak=best["Model_Peak_SNP"],
                           Best_LMM_mlogP=best["Model_Peak_mlogP"], Best_LMM_n_SNPs_1e5=best["n_SNPs_1e5"]))
    return output


def scorecard(tier, rows, opts, qc, folder):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.4), gridspec_kw={"width_ratios": [1.55, 1]})
    fig.subplots_adjust(wspace=.58)
    left.set_title(f"Tier {tier}    ·    Strongest compared LMM in each region")
    b, e = thresholds(qc)
    for r in rows:
        if r["Best_LMM"] == "NA":
            continue
        warn = r["QC_Flag"] != "PASS"
        left.scatter(r["Best_LMM_n_SNPs_1e5"], r["Best_LMM_mlogP"], color=GOLD if warn else TEAL,
                     marker="X" if warn else "o", lw=.55, edgecolor="white", s=43, zorder=3)
    left.axhline(b, ls="--", lw=1, color=RED, label="Bonferroni")
    left.axhline(e, ls=":", lw=1, color=SLATE, label="M_eff")
    left.set(xlabel="Markers at P ≤ 10⁻⁵ in the winning model    ·    × QC warning", ylabel="Maximum −log₁₀(P)")
    left.legend(loc="lower center", bbox_to_anchor=(.5, -.33), ncol=2, fontsize=8)
    counts = {"All regions": len(rows), "With marker": sum(r["Best_LMM"] != "NA" for r in rows),
              "QC passed": sum(r["QC_Flag"] == "PASS" for r in rows),
              "No tier change": sum(r["Tier_Changed"] == "No" for r in rows),
              "No model QC alert": sum(r["CampA_QC_Warn_Models"] == "None" and r["CampA_QC_Missing_Models"] == "None"
                                       for r in rows)}
    if tier == 1:
        counts["Retained at strict LD"] = sum(r["Tier1_Retained_Strict_r2"] == "Yes" for r in rows)
        counts["All single omissions"] = sum(r["Tier1_Retained_All_Single_Omissions"] == "Yes" for r in rows)
    bars = right.barh(list(counts), list(counts.values()), color=[SLATE]+[TEAL]*(len(counts)-1), height=.6)
    right.bar_label(bars, padding=4, fontsize=9)
    right.set_xlim(0, max(1, len(rows))*1.18)
    right.invert_yaxis()
    right.set_title("Separate diagnostics    ·    Region counts")
    right.spines[["bottom", "left"]].set_visible(False)
    right.set_xticks([])
    right.tick_params(axis="y", length=0)
    if not rows:
        empty(left, f"No Tier {tier} regions")
    save(fig, folder/f"Tier{tier}_Scorecard", opts)


def conditional(ev, ids, opts, folder):
    pairs = [r for r in ev.pairs if r["QTL_ID"] in ids]
    write_tsv(folder/"Conditional_Comparisons.tsv", ev.pair_fields, pairs)
    if not pairs:
        return
    names = {"shared": "Shared samples", "given_other": "Given other gene",
             "extra_given_other": "Added to other", "shared_peak_called": "Peak called",
             "given_peak": "Given peak", "extra_given_other_and_peak": "Added to other + peak"}
    data = []
    for r in pairs:
        value = -math.log10(max(1e-300, float(r["P"]))) if r["Status"] == "OK" else np.nan
        label = f"{r['QTL_ID'].removeprefix('QTL_')}    {r['Gene_ID']}  |  {r['Other']}"
        data.append((label, r["Model"], value))
    frame = pd.DataFrame(data, columns=["pair", "model", "P"]).pivot(index="pair", columns="model", values="P")
    frame = frame.reindex(columns=list(names)).rename(columns=names)
    for start in range(0, len(frame), 24):
        part = frame.iloc[start:start+24]
        fig, ax = plt.subplots(figsize=(9.3, max(2.5, len(part)*.276)))
        cmap = plt.get_cmap("YlGnBu").with_extremes(bad="#e2e8ee")
        img = ax.imshow(part.to_numpy(), aspect="auto", interpolation="nearest", vmin=0, vmax=6, cmap=cmap)
        ax.set_xticks(range(len(names)), part.columns, rotation=23, ha="right", fontsize=8)
        ax.set_yticks(range(len(part)), part.index, fontsize=7.6)
        for (i, j), x in np.ndenumerate(part.to_numpy()):
            ax.text(j, i, f"{x:.2f}" if np.isfinite(x) else "—", ha="center", va="center",
                    color="white" if x > 3.6 else INK, fontsize=7.6)
        ax.set_title(f"{ev.trait}    ·    Conditional comparisons    ·    Focal gene | other gene", fontsize=10)
        fig.colorbar(img, ax=ax, fraction=.028, pad=.02).set_label("Raw −log₁₀(P)    ·    — unavailable")
        save(fig, folder/f"Conditional_{start//24+1:02d}", opts)


def audit(batch, opts, contents, peaks, folder):
    if batch.fast3_regions:
        from workflow.scripts.stage08.sensitivity import HEADER
        write_tsv(folder/"Fast3_Sensitivity.tsv", HEADER,
                  [r for t in opts.traits for r in batch.fast3_regions[t]])
    subset = [r for r in batch.robust if r["Trait"] in opts.traits and include(r, opts)]
    regions = peak_audit(subset, peaks)
    write_tsv(folder/"QTL_Review.tsv", batch.audit_fields+BEST_FIELDS, regions)
    for tier in opts.tiers:
        current = [r for r in regions if r["Evidence_Tier"] == f"Tier {tier}"]
        write_tsv(folder/f"Tier{tier}_Review.tsv", batch.audit_fields+BEST_FIELDS, current)
        scorecard(tier, current, opts, batch.qc, folder)
    for ev in contents:
        ids = {q["QTL_ID"] for q in regions if q["Trait"] == ev.trait}
        conditional(ev, ids, opts, folder/ev.trait)
