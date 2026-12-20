"""Requested marker-by-trait *marginal* effects from the standardized rMVP MLM scan."""
import math

from .peaks import p_order
from .style import RED, TEAL, SLATE, plt, save, write_tsv, title, fit_line


FIELDS = "Trait Model SNP CHR BP A1 A2 BETA SE Lower95 Upper95 P Status".split()


def markers(opts, qtls):
    if opts.forest_snps:
        return opts.forest_snps
    # One shared list for every trait. Without tier 1, take each trait's strongest selected region.
    targets = [r["Rep_SNP"] for r in qtls if r["Evidence_Tier"]=="Tier 1"]
    if not targets:
        for t in opts.traits:
            group = [r for r in qtls if r["Trait"]==t]
            if group:
                targets.append(min(group, key=lambda r:p_order(r["Min_P"]))["Rep_SNP"])
    return list(dict.fromkeys(targets))


def estimates(snps, trait, panel, scan):
    rows = []
    for sid in snps:
        i = panel.index(sid)
        row = dict(Trait=trait, Model="rmvp_mlm", SNP=sid, CHR=panel.chrom[i], BP=panel.bp[i],
                   A1=panel.a1[i], A2=panel.a2[i], BETA="NA", SE="NA", P="NA",
                   Lower95="NA", Upper95="NA", Status="NOT_TESTED")
        if math.isfinite(scan.p[i]):
            b, se = scan.beta[i], scan.se[i]
            row.update(BETA=b,P=scan.p[i],Status="NO_SE")
            if math.isfinite(se) and se>0:
                row.update(SE=se, Lower95=b-1.96*se, Upper95=b+1.96*se, Status="OK")
        rows.append(row)
    return rows


def effect_axis(ax, rows, compact=False):
    """Intervals are on each trait's own scale. No pooling across outcomes."""
    ax.axvline(0, color=SLATE, ls="--", lw=.8)
    ax.grid(axis="x", color="#e8eef2", lw=.55)
    labels = []
    for i, r in enumerate(rows):
        labels.append(r["Trait"] if compact else f"{r['SNP']}    {r['A1']}/{r['A2']}    {r['Trait']}")
        if r["Status"]=="OK":
            col = TEAL if r["BETA"]>0 else RED
            ax.errorbar(r["BETA"],i,xerr=1.96*r["SE"],color=col,capsize=3,fmt="o",ms=5,lw=1.35)
            label = f"{r['BETA']:+.3g}   [{r['Lower95']:.3g}, {r['Upper95']:.3g}]     P={r['P']:.3g}"
        else:
            label = r["Status"].replace("_"," ")
        ax.text(1.025,i,label,transform=ax.get_yaxis_transform(),fontsize=7.6,va="center")
    ax.set_ylim(len(rows)-.45,-.55)
    ax.set_yticks(range(len(rows)),labels,fontsize=8)
    for label in ax.get_yticklabels():
        fit_line(label,ax.figure.bbox.width*(.14 if compact else .29))
    ax.set_xlabel("Effect per copy of A1   ·   95% CI")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y",length=0)


def draw_forest(records, opts, folder):
    markers = list(dict.fromkeys(r["SNP"] for r in records))
    lookup = {(r["SNP"],r["Trait"]): r for r in records}
    rows = [lookup[s,t] for s in markers for t in opts.traits]
    if len(rows)!=len(records):
        raise ValueError("Duplicate or missing MLM forest cells")
    write_tsv(folder/"rMVP_MLM.tsv", FIELDS, rows)
    for first in range(0,len(rows),22):
        page = rows[first:first+22]
        height = max(3.5, 1.8+len(page)*.36)
        fig,ax = plt.subplots(figsize=(13.1,height))
        fig.subplots_adjust(left=.305,right=.687,top=1-.96/height,bottom=.58/height)
        title(fig, "Marker effects across traits   ·   rMVP MLM",
              "SNP, A1/A2 and trait    ·    Marginal effects in original units    ·    Normal 95% intervals    ·    Unadjusted P")
        effect_axis(ax,page)
        save(fig,folder/f"Forest_{first//22+1:02d}",opts)
