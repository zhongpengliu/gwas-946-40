"""Keep the consensus interval, model maximum and fine-mapping inputs distinct."""
import math
from dataclasses import dataclass

import numpy as np

from .genome import span


PEAK_FIELDS = """Trait Model QTL_ID Evidence_Tier Plot_Tier_Key QC_Flag CHR Start End Rep_SNP Rep_BP
Status Model_Peak_SNP Model_Peak_BP Model_Peak_GX Model_Peak_P Model_Peak_mlogP n_SNPs_1e5
Master_Min_P Rep_P Rep_P_Model Min_P_SNP Min_P_Model Signal_Index Signal_Count Signal_Status N_CampA N_CampB Matched_Known_Gene All_Known_Genes_50kb TierA_Genes Top_Prioritized_Genes""".split()
WARN = "Tier 3_InterChrLD"
KEYS = ("Tier 1", "Tier 2", "Tier 3", WARN)


def p_order(value):
    """A LOD-only region lacks a marginal P. Sort after observed values without filling it in."""
    return math.inf if value=="NA" else float(value)


def add_candidates(peaks, candidates):
    """Annotate only the same trait and QTL. Do not infer gene scores from proximity."""
    by_region = {}
    for row in candidates:
        if row["Priority_Class"] == "Novel_Star_TierA":
            key = row["Trait"], row["QTL_ID"]
            by_region.setdefault(key, []).append(row["Gene_ID"])
    for peak in peaks:
        key = peak["Trait"], peak["QTL_ID"]
        peak["TierA_Genes"] = "; ".join(by_region.get(key, []))


def tier_key(q):
    if q["Evidence_Tier"] == "Tier 3" and "WARN_InterChrLD" in q["QC_Flag"]:
        return WARN
    return q["Evidence_Tier"]


def include(q, opts):
    return int(q["Evidence_Tier"][-1]) in opts.tiers and not (opts.hide_interchr_ld and tier_key(q) == WARN)


def overlay(qtls, opts, atlas, model, panel, scan):
    records = []
    codes = np.zeros(len(scan.p), dtype="u1")
    for q in qtls:
        if not include(q, opts):
            continue
        key = tier_key(q)
        c, left, right = int(q["CHR"]), int(q["Start"]), int(q["End"])
        panel.index(q["Rep_SNP"], c, q["Rep_BP"])
        i, n = int(q.get("Signal_Index", 1)), int(q.get("Signal_Count", 1))
        ix = panel.region(c, left-10_000 if i == 1 else left, right+10_000 if i == n else right)
        ix = ix[np.isfinite(scan.p[ix])]
        r = {k: q.get(k, "NA") for k in PEAK_FIELDS}
        r.update(Model=model, Plot_Tier_Key=key, Master_Min_P=q["Min_P"],
                 n_SNPs_1e5=int((scan.p[ix] <= 1e-5).sum()), Status="NO_MARKER")
        if len(ix):
            tower = ix[scan.p[ix] <= 10**-3.5]
            codes[tower] = np.maximum(codes[tower], 4-KEYS.index(key))
            i = ix[np.argmin(scan.p[ix])]
            r.update(Status="OK", Model_Peak_SNP=panel.snp[i], Model_Peak_BP=int(panel.bp[i]),
                     Model_Peak_GX=int(panel.gx[i]), Model_Peak_P=float(scan.p[i]),
                     Model_Peak_mlogP=-math.log10(scan.p[i]))
        bp = r["Model_Peak_BP"] if len(ix) else int(q["Rep_BP"])
        r["Matched_Known_Gene"], r["All_Known_Genes_50kb"] = atlas.symbols(q, bp)
        records.append(r)
    return records, codes


class Scale:
    """A visible gap separates the two slopes. Both ranges include the original observations."""
    def __init__(self, peak, requested, bonf):
        self.split = None
        self.gap = .85
        ymax = max(peak, bonf, 2.)
        if requested == "auto":
            split = max(11, math.ceil(bonf+3))
            if peak >= 18 and peak > split:
                self.split = split
        elif requested != "off" and peak > float(requested):
            self.split = float(requested)
        if self.split:
            self.raw_top = 5*math.ceil((ymax*1.12)/5)
            self.slope = .42*self.split/(self.raw_top-self.split)
            self.limit = self(self.raw_top)
        else:
            self.limit = max(5, ymax*1.24)

    def __call__(self, v):
        if not self.split:
            return v
        above = self.split+self.gap+(v-self.split)*self.slope
        return (v if v <= self.split else above) if np.isscalar(v) else np.where(v <= self.split, v, above)


@dataclass
class Track:
    trait: str
    model: str
    peaks: list
    x: np.ndarray
    y: np.ndarray
    code: np.ndarray
    lam: float
    gate: str
    n: int
    catalog: bool = False


def track(batch, panel, scan, opts, atlas, t, model, qtls):
    """Reduce only the dense plotting background. Preserve all points at or above 3.5."""
    peaks, codes = overlay(qtls, opts, atlas, model, panel, scan)
    idx = np.flatnonzero(np.isfinite(scan.p))
    high = scan.p[idx] <= 10**-3.5
    background = idx[~high]
    # Occupancy of a fine grid for sub-pixel overplotting, keeping real SNP coordinates.
    cell = (panel.gx[background]*5000//span())*256 + (-np.log10(scan.p[background])*55).astype(int)
    _, first = np.unique(cell, return_index=True)
    seen = np.r_[background[first], idx[high]]
    code = np.where(codes[seen], codes[seen].astype(int), -(panel.chrom[seen] % 2))
    stats = batch.scans[t][model]
    return Track(t, model, peaks, panel.gx[seen], -np.log10(scan.p[seen]), code.astype("i1"),
                 stats["Lambda_GC"], stats["Lambda_Gate"], len(idx))
