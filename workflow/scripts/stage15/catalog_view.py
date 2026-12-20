"""Reconstruct the Stage13 manuscript view from the selected batch's rMVP MLM data."""
import numpy as np

from .annotations import aliases
from .genome import LENGTH
from .peaks import Track
from .style import write_tsv

KEYS = ("Catalog", "TierA")
FIELDS = """Trait Model QTL_ID Gene_ID Symbol Trait_Category_Match Kind CHR Search_Start Search_End
SNP BP P Status Displayed""".split()


def peak(gene, kind, left, right, panel, scan):
    chrom = int(gene["CHR"])
    left, right = max(1, left), min(LENGTH[chrom], right)
    names = aliases(gene) if kind=="Catalog" else [gene["Gene_ID"]]
    row = dict(Trait=gene["Trait"], Model="rmvp_mlm", QTL_ID=gene["QTL_ID"], CHR=chrom,
               Gene_ID=gene["MSUID"] if kind=="Catalog" else gene["Gene_ID"], Symbol="; ".join(names),
               Trait_Category_Match=gene.get("Trait_Category_Match", "Not_assessed"),
               Kind=kind, Search_Start=left, Search_End=right, SNP="NA", BP="NA", P="NA",
               Status="NO_MARKER_P_LE_0.01", Displayed="No")
    ii = panel.region(chrom, left, right)
    ok = ii[scan.p[ii] <= .01]
    if len(ok):
        i = ok[scan.p[ok].argmin()]
        row.update(SNP=panel.snp[i], BP=panel.bp[i], P=scan.p[i], Status="OK",
                   Model_Peak_SNP=panel.snp[i], Model_Peak_BP=panel.bp[i], Model_Peak_GX=panel.gx[i],
                   Model_Peak_mlogP=-np.log10(scan.p[i]), Plot_Tier_Key=kind)
    return row


def candidate_peaks(candidates, panel, scan):
    rows = []
    for g in candidates:
        if g["Priority_Class"]=="Novel_Star_TierA":
            mid = (int(g["Start"])+int(g["End"]))//2
            rows.append(peak(g, "TierA", mid-150_000, mid+150_000, panel, scan))
    return rows


def displayed(rows, opts):
    """Pin an alias before thinning crowded annotations. Keep every search in the table."""
    used = set()
    pins = {s.lower() for s in opts.pin_labels}
    selected = []
    for kind, cap, width in (("Catalog", 8, 1_800_000), ("TierA", 5, 1_500_000)):
        group = []
        for r in rows:
            if r["Kind"] != kind or r["Status"] != "OK":
                continue
            names = r["Symbol"].split("; ")
            pinned = [s for s in names if s.lower() in pins]
            r["Pinned"] = bool(pinned or {r["Gene_ID"].lower(),r["QTL_ID"].lower()} & pins)
            if kind=="Catalog" and r["Trait_Category_Match"]=="No" and not (opts.all_known_genes or r["Pinned"]):
                continue
            r["Label"] = (pinned or names)[0]
            group.append(r)
        group.sort(key=lambda r:(not r["Pinned"], r["Trait_Category_Match"]!="Yes", r["P"], r["Gene_ID"]))
        taken = set()
        for r in group:
            cell = r["CHR"], r["BP"]//width
            if len(taken) >= cap or cell in taken or r["SNP"] in used:
                continue
            r["Displayed"] = "Yes"
            used.add(r["SNP"])
            taken.add(cell)
            selected.append(r)
    return selected


def catalog_track(t, batch, opts, ev, qtls, panel, scan, folder):
    bounds = {q["QTL_ID"]: (int(q["Start"]),int(q["End"])) for q in qtls}
    rows = [peak(g, "Catalog", *bounds[g["QTL_ID"]], panel, scan) for g in ev.known]
    rows.extend(candidate_peaks([g for g in ev.candidates if g["QTL_ID"] in bounds], panel, scan))
    shown = displayed(rows, opts)
    write_tsv(folder/f"{t}_Catalog_Searches.tsv", FIELDS, rows)
    # Keep every P <= .01 and sample only the dense background in genomic order.
    idx = np.flatnonzero(np.isfinite(scan.p))
    hits = scan.p[idx] <= .01
    bg = idx[~hits]
    seen = np.r_[bg[::max(1,len(bg)//60_000)], idx[hits]]
    summary = batch.scans[t]["rmvp_mlm"]
    return Track(t, "rmvp_mlm", shown, panel.gx[seen], -np.log10(scan.p[seen]), -(panel.chrom[seen]%2),
                 summary["Lambda_GC"], summary["Lambda_Gate"], len(idx), catalog=True)
