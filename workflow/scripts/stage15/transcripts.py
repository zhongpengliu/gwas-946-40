"""Gene-scale transcript drawings with one callout per selected consequence."""
import textwrap
from matplotlib.patches import Rectangle
import numpy as np

from .style import GOLD, INK, RED, SLATE, TEAL, plt, save, title


def draw_transcripts(genes, changes, trait, anchor, folder, opts):
    """Prefer .1 as in the old gene view. Longer lists continue on the next row."""
    if opts.transcript_view == "union":
        return
    panels = []
    for g in genes:
        rows = [v for v in changes.get(g["Gene_ID"],[]) if v["Transcript_Role"]=="Primary"]
        for i in range(0,max(1,len(rows)),5):
            panels.append((g, rows[i:i+5], i, len(rows)))
    for page in range(0,len(panels),3):
        group = panels[page:page+3]
        height = 1.15 + 3.1*len(group)
        fig, axes = plt.subplots(len(group),1, figsize=(12.5,height), squeeze=False)
        fig.subplots_adjust(top=1-1.18/height,bottom=.5/height,left=.055,right=.955,hspace=.58)
        title(fig, f"{trait}   ·   Primary transcripts", f"Anchor {anchor}    ·    Signed distances in bp    ·    "
              "Red HIGH    ·    Orange MODERATE    ·    Each row has its own genomic scale")
        for ax, (gene, subset, first, total) in zip(axes[:,0],group):
            draw_gene(ax, gene, subset, first, total)
        save(fig, folder/f"Primary_Transcripts_{1+page//3:02d}", opts)


def draw_gene(ax, gene, rows, first, total):
    lo, hi = gene["Start"], gene["End"]
    length = max(1,hi-lo)
    strand = gene["Strand"]
    symbol = gene["Known_Symbol"]
    name = gene["Primary_Transcript"]
    if name=="NA":
        name = gene["Gene_ID"] + "  ·  No transcript ID"
    if symbol and symbol!="-":
        name += f"  ·  {symbol[:24]}"
    exons = gene["primary_exons"]
    note = f"{len(exons)} exons   ·   {strand} strand   ·   SnpEff {gene['SnpEff_Coverage']}"
    if total:
        note += f"   ·   Records {first+1}–{first+len(rows)} of {total}"
    ax.set_title(name, loc="left", color=INK, fontsize=10)
    ax.set_title(note, loc="right", color=SLATE, fontsize=8, weight="normal")
    ax.set(xlim=((lo-.04*length)/1000,(hi+.04*length)/1000), ylim=(-.3,1.36),
           xlabel=f"Chromosome {gene['CHR']}  (kb)")
    ax.ticklabel_format(useOffset=False, axis="x")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.plot([lo/1000,hi/1000],[0,0], lw=1.4, color=TEAL)
    for a,b in exons:
        ax.add_patch(Rectangle((a/1000,-.09),(b-a+1)/1000,.18,facecolor=TEAL))
    ax.scatter([(hi if strand=="+" else lo)/1000], [0], marker=">" if strand=="+" else "<",
               color=TEAL, s=45)
    if not rows:
        msg = ("Annotation incomplete for this gene" if gene["SnpEff_Coverage"]!="FULL"
               else "No HIGH or MODERATE entry for this transcript")
        ax.text(.5,.59,msg,ha="center",va="center",color=SLATE,transform=ax.transAxes)
    slots = np.linspace(lo+.085*length,hi-.085*length,len(rows)) if len(rows)>1 else [(lo+hi)/2]
    for m, slot in zip(sorted(rows,key=lambda r:r["BP"]), slots):
        color = RED if m["Impact"]=="HIGH" else GOLD
        short = textwrap.shorten(m["Effect"].replace("_"," "), width=22, placeholder="…")
        change = m["Change"]
        if len(change)>23:
            change = change[:12]+"…"+change[-9:]
        label = f"{change}\n{short}\n{m['BP']:,} bp\nΔ {m['Distance_From_Anchor_BP']:+,} bp"
        x = m["BP"]/1000
        ax.scatter([x],[.12], color=color,s=16,zorder=4)
        ax.annotate(label,(x,.12),(slot/1000,.81),ha="center",va="center",fontsize=8,
                    color=INK,linespacing=1.3,
                    bbox=dict(boxstyle="round,pad=.44",facecolor="white",edgecolor=color,lw=.85),
                    arrowprops=dict(arrowstyle="-",color=color,lw=.8))
