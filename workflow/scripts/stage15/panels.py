"""Publication panels from the selected quantitative traits, genes and marker groups."""
import itertools
import numpy as np
import pandas as pd

from .annotations import short_symbol
from .forest import FIELDS as FOREST_FIELDS, effect_axis
from .genome import LENGTH
from .local_data import GENE_FIELDS, VARIANT_FIELDS, gene_models, local_genes
from .locus import ALLELE_FIELDS, contrasts, gene_axis, genotypes, local_ld
from .combinations import stack_axis
from .materials import material_calls, score_axis
from .population import correlations
from .style import (INK, LIGHT, MODEL, PURPLE, RED, SLATE, TEAL, boxes, display_p, empty,
                    fit_line, plt, save, title)
from .transcripts import draw_transcripts
from .variant_context import VariantContext
from .workbook import workbook


def detail_targets(panel, opts, markers, gff, chrom_map=None):
    """Use the same anchor for all traits. An unranked gene can be inspected without a new test."""
    targets = {}
    def add(sid, kb):
        i = panel.index(sid)
        c, bp = int(panel.chrom[i]), int(panel.bp[i])
        if sid in targets:
            kb = max(kb, targets[sid]["kb"])
        targets[sid] = dict(c=c, bp=bp, kb=kb, bounds=(c,max(1,bp-kb*1000),min(LENGTH[c],bp+kb*1000)))

    def nearest(c, bp, kb):
        idx = panel.region(c, bp-kb*1000, bp+kb*1000)
        if not len(idx):
            raise ValueError(f"No BIM marker within {kb} kb of Chr{c}:{bp}")
        add(panel.snp[idx[np.argmin(abs(panel.bp[idx]-bp))]], kb)

    explicit = opts.detail_genes or opts.loci or opts.forest_snps
    for sid in (opts.forest_snps if explicit else markers):
        add(sid, opts.window_kb)
    for _, c, bp, kb in opts.loci:
        nearest(c, bp, kb)
    windows = [(r["c"],r["bp"]-50000,r["bp"]+50000) for r in targets.values()]
    genes = gene_models(gff, windows, set(opts.detail_genes), chrom_map) if windows or opts.detail_genes else {}
    for gid in opts.detail_genes:
        g = genes[gid]
        mid = (g["Start"]+g["End"])//2
        if not any(c==g["CHR"] and lo<=mid<=hi for c,lo,hi in (r["bounds"] for r in targets.values())):
            nearest(g["CHR"],mid,opts.window_kb)
    return targets, genes


def gene_gaps(genes):
    rows = []
    ordered = sorted(genes, key=lambda g:(g["CHR"],g["Start"],g["End"],g["Gene_ID"]))
    for a,b in itertools.combinations(ordered, 2):
        if a["CHR"]==b["CHR"]:
            rows.append(dict(Gene_1=a["Gene_ID"], Gene_2=b["Gene_ID"], CHR=a["CHR"],
                             Intergenic_BP=max(0,b["Start"]-a["End"]-1),
                             Overlap_BP=max(0,min(a["End"],b["End"])-b["Start"]+1)))
    return rows


def chosen_genes(spec, models, atlas):
    c, lo, hi = spec["bounds"]
    chosen = []
    for gid in atlas.opts.detail_genes:
        g = models[gid]
        if g["CHR"]==c and lo<=(g["Start"]+g["End"])//2<=hi:
            distance = max(0,g["Start"]-spec["bp"],spec["bp"]-g["End"])
            label = short_symbol(atlas.known[gid]) if gid in atlas.known else "-"
            chosen.append(dict(g, Role="Requested", Known_Symbol=label, Dist_to_Lead_kb=distance/1000))
    if not chosen:
        chosen = [g for g in local_genes(models,c,spec["bp"],atlas) if g["Role"]=="Gene_track"]
    return sorted(chosen,key=lambda g:g["Start"])


def phenotype_panels(batch, atlas, folder):
    group = "Subspecies" if atlas.has_subspecies else "Subpop"
    for first in range(0,len(atlas.opts.traits),4):
        traits = atlas.opts.traits[first:first+4]
        height = 1.45+3.15*max(1,(len(traits)+1)//2)
        fig = plt.figure(figsize=(14.9,height))
        grid = fig.add_gridspec(max(1,(len(traits)+1)//2),3, width_ratios=[1,1,1.03],
                                left=.068,right=.97,top=1-1.01/height,bottom=.61/height,hspace=.59,wspace=.39)
        title(fig,"Trait distributions and pairwise correlations",
              f"Groups by {group}    ·    Each point represents an accession    ·    Pearson r with paired sample counts")
        for j,t in enumerate(traits):
            ax = fig.add_subplot(grid[j//2,j%2])
            y = batch.values[t].dropna()
            groups = atlas.samples.loc[y.index,group].replace("", "Unlabelled")
            labels = sorted(groups.unique())
            boxes(ax,labels,[y[groups==g].to_numpy() for g in labels],batch.cfg["random_seed"])
            fit_line(ax.set_title(f"{j+1}   {atlas.title(t)}",fontsize=10),ax.bbox.width*.97)
            ax.set_ylabel("Phenotype")
        ax = fig.add_subplot(grid[:,2])
        corr,n = correlations(batch.values[traits])
        # Numeric keys avoid clipping very long trait names.
        ax.imshow(corr.to_numpy(),vmin=-1,vmax=1,cmap="RdBu_r")
        for i in range(len(traits)):
            for j in range(len(traits)):
                r = corr.iloc[i,j]
                label = f"{r:.2f}" if np.isfinite(r) else "NA"
                ax.text(j,i,f"{label}\nn={n.iloc[i,j]}",ha="center",va="center",
                        fontsize=8,color="white" if abs(r)>.53 else INK)
        keys = [str(i+1) for i in range(len(traits))]
        ax.set_xticks(range(len(traits)),keys)
        ax.set_yticks(range(len(traits)),keys)
        ax.set_title("Pearson r    ·    Panel order",fontsize=10)
        save(fig,folder/f"Phenotypes_{first//4+1:02d}",atlas.opts)



def association_axis(ax, t, panel, idx, p, lead, ld, thresholds):
    """The anchor can be untested for a particular trait. Never draw a substitute P value."""
    valid = np.isfinite(p)
    if not valid.any():
        empty(ax, "No tested markers")
        return
    x = panel.bp[idx]/1e6
    colors = [LIGHT, "#4685b6", TEAL, "#ed9e30", RED]
    for k, color in enumerate(colors):
        use = valid & (ld >= k*.2) & (ld < (k+1)*.2 if k<4 else ld <= 1.)
        if use.any():
            ax.scatter(x[use],-np.log10(p[use]),color=color,s=9,lw=0,rasterized=True)
    gap = valid & ~np.isfinite(ld)
    if gap.any():
        ax.scatter(x[gap],-np.log10(p[gap]),color=SLATE,marker="x",s=10,lw=.7)
    j = np.searchsorted(idx,lead)
    if valid[j]:
        ax.scatter(x[j],-np.log10(p[j]),color=PURPLE,marker="D",ec="white",zorder=6,s=50)
    ax.axvline(x[j],color=PURPLE,lw=.65,ls="--")
    for y,color in zip(thresholds,[RED,SLATE]):
        ax.axhline(-np.log10(y),ls=":",lw=.85,color=color)
    fit_line(ax.set_title(t,fontsize=9),ax.bbox.width*.95)
    ax.ticklabel_format(useOffset=False,axis="x")
    ax.set(ylabel="−log₁₀(P)",xlabel=f"Chr{panel.chrom[lead]}  (Mb)",ylim=(0,max(-np.log10(p[valid].min()),
           -np.log10(min(thresholds)))*1.16))


def detail_page(sid, batch, atlas, panel, idx, ld, pvalues, genes, variants, groups, effects, traits, stem):
    """One locus, one LD anchor and up to four traits on the same page."""
    opts = atlas.opts
    i = panel.index(sid)
    a,b = panel.a1[i], panel.a2[i]
    fig = plt.figure(figsize=(15.8,12.9))
    n = len(traits)
    gs = fig.add_gridspec(4,n, left=.145,right=.975,top=.88,bottom=.06,hspace=.72,wspace=.34,
                          height_ratios=[1.2,1,1,.95])
    title(fig,f"Chr{panel.chrom[i]}   ·   {panel.bp[i]:,} bp     |     {sid}     |     A1/A2   {a}/{b}",
          f"{MODEL[opts.model]}   ·   Purple diamond = tested anchor   ·   Panel LD r² in 0.2 steps, light blue to red"
          "   ·   Dotted lines = Bonferroni and effective-test cutoffs")
    for j,t in enumerate(traits):
        association_axis(fig.add_subplot(gs[0,j]),t,panel,idx,pvalues[t],i,ld,
                         (batch.qc["bonf_p"],batch.qc["p_eff"]))
        ax = fig.add_subplot(gs[2,j])
        summary, arrays = groups[t]
        if all(map(len,arrays)):
            boxes(ax,[b+"/"+b,a+"/"+a],arrays,batch.cfg["random_seed"],[SLATE,TEAL])
            fit_line(ax.set_title(f"{t}   ·   MW P={display_p(summary['MW_P'])}",fontsize=9),ax.bbox.width*.95)
            ax.set_ylabel("Phenotype")
        else:
            empty(ax,"Both homozygote groups required")
    ax = fig.add_subplot(gs[1,:])
    gaps = gene_gaps(genes)
    note = "    ·    ".join(f"{r['Gene_1']} ↔ {r['Gene_2']}   {r['Intergenic_BP']:,} bp"
                            for r in gaps if not r["Overlap_BP"])
    fit_line(ax.set_title("Gene models and intergenic gaps    ·    "+note if note else "Gene models",
                          fontsize=9),ax.bbox.width*.98)
    gene_axis(ax,genes,int(panel.bp[i]),variants,primary=opts.transcript_view=="primary")
    effect_grid = gs[3,:].subgridspec(1,2,width_ratios=[.63,.37])
    ax = fig.add_subplot(effect_grid[0,0])
    ax.set_title("rMVP MLM    ·    Marginal effect on each trait's scale    ·    All P values unadjusted",fontsize=9)
    effect_axis(ax,[effects[t] for t in traits],compact=True)
    save(fig,stem,opts)


def marker_panels(batch, atlas, panel, targets, models, contents, folder):
    opts = atlas.opts
    by_trait = {ev.trait:ev for ev in contents}
    # Legacy annotations can differ between traits. Keep their coverage and rows separate.
    contexts = {t:VariantContext(batch,t,ev.genes,panel) for t,ev in by_trait.items()}
    for number, (sid,spec) in enumerate(targets.items(),1):
        i = panel.index(sid)
        c,lo,hi = spec["bounds"]
        root = folder/f"{number:02d}_Chr{c}_{spec['bp']}"
        root.mkdir(parents=True)
        idx = panel.region(c,lo,hi)
        calls,ld,n = local_ld(panel,idx,i)
        genes = chosen_genes(spec,models,atlas)
        assoc = pd.DataFrame(dict(SNP=panel.snp[idx],BP=panel.bp[idx],R2=ld,N_Paired=n))
        pvalues,groups,effects = {},{},{}
        stats,annotations,models_per_trait = [],[],[]
        seen = {}
        for t,ev in by_trait.items():
            pvalues[t] = ev.local_p[sid]
            assoc["P:"+t] = pvalues[t]
            effects[t] = next(r for r in ev.forest if r["SNP"]==sid)
            geno = genotypes(atlas.samples,batch.values[t],calls,panel.a1[i],panel.a2[i])
            rows,selected = contrasts(geno)
            groups[t] = selected[0]
            stats.extend(dict(Trait=t,**r) for r in rows)
            variants = contexts[t].annotate(genes,spec["bp"])
            models_per_trait.extend(dict(Trait=t,**g) for g in genes)
            for v in variants.values():
                for r in v:
                    annotations.append(dict(Trait=t,**r))
                    seen[r["Gene_ID"],r["SNP"],r["Transcript"],r["Effect"],r["Change"]] = r
        assoc.to_csv(root/"Association_LD.tsv",sep="\t",index=False,mode="x",na_rep="NA")
        # For an older batch show the union with explicit trait provenance in the workbook.
        union = {g["Gene_ID"]:[r for r in seen.values() if r["Gene_ID"]==g["Gene_ID"]] for g in genes}
        source = "Panel" if all(ctx.source=="PANEL" for ctx in contexts.values()) else "Tier 1/2 union"
        if source!="Panel":
            for g in genes:
                coverage = {r["SnpEff_Coverage"] for r in models_per_trait if r["Gene_ID"]==g["Gene_ID"]}
                g["SnpEff_Coverage"] = next(iter(coverage)) if len(coverage)==1 else "VARIES"
        ids = list(dict.fromkeys([sid]+[r["SNP"] for r in seen.values()]))
        gt = dict(zip(ids,panel.dosages([panel.index(s) for s in ids])))
        materials = material_calls(atlas.samples,batch.values[opts.traits],panel,gt).reset_index()
        materials.to_csv(root/"Materials.tsv",sep="\t",index=False,mode="x",na_rep="NA")
        workbook(root/"Marker_and_Gene_Detail.xlsx",[
            ("Marginal_MLM",FOREST_FIELDS,list(effects.values())),
            ("Homozygotes",["Trait",*ALLELE_FIELDS],stats),
            ("Gene_models",["Trait",*GENE_FIELDS],models_per_trait),
            ("Gene_distances","Gene_1 Gene_2 CHR Intergenic_BP Overlap_BP".split(),gene_gaps(genes)),
            ("Consequences",["Trait",*VARIANT_FIELDS],annotations),
            ("Materials",list(materials.columns),materials.fillna("NA").to_dict("records"))])
        draw_transcripts(genes,union,source,sid,root,opts)
        for first in range(0,len(opts.traits),4):
            for g in range(0,max(1,len(genes)),4):
                detail_page(sid,batch,atlas,panel,idx,ld,pvalues,genes[g:g+4],union,
                            groups,effects,opts.traits[first:first+4],root/f"Detail_{first//4+1:02d}_{g//4+1:02d}")


def score_panels(scores, stacks, atlas, folder):
    panels,audit = scores
    data = {r["Trait"]:r for r in audit}
    labels = list(stacks)
    for first in range(0,max(len(data),len(labels)),4):
        traits = atlas.opts.traits[first:first+4]
        groups = labels[first:first+4]
        n = max(len(traits),len(groups))
        height = 1.7+3.6*n
        fig,axes = plt.subplots(n,2,figsize=(13.6,height),squeeze=False)
        fig.subplots_adjust(left=.07,right=.975,top=1-1.10/height,bottom=.72/height,hspace=.59,wspace=.23)
        title(fig,"Allele scores and genotype combinations",
              "Left · internal evaluation after panel-wide selection     Right · target homozygotes in complete genotypes, raw P")
        for i,(ax,bx) in enumerate(axes):
            if i<len(traits):
                t = traits[i]
                score_axis(ax,t,panels,data[t],atlas)
            else:
                ax.set_axis_off()
            if i<len(groups):
                name = groups[i]
                stack_axis(bx,name,*stacks[name])
            else:
                empty(bx,"No additional stacking group")
        save(fig,folder/f"Allele_Panels_{first//4+1:02d}",atlas.opts)
