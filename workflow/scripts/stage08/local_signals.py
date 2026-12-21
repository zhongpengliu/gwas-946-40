"""Resolve local associations within a physical parent. LD alone cannot prove independence."""
from itertools import combinations

from workflow.scripts.stage08.trait_hit_qc import dosage_r2


SIGNAL_FIELDS = ("Parent_Start", "Parent_End", "Parent_Rep_SNP", "Signal_Index",
                 "Signal_Count", "Signal_Status", "Max_Split_r2", "Max_Split_r2_Pheno")


def hit_order(hit):
    """Stable within-model order, also used for the smallest-P comparison."""
    p = hit["P"]
    return (p is None, p if p is not None else 1., -(hit["STAT"] or 0.),
            hit["BP"], hit["SNP"], hit["MODEL"])


def choose_lead(leads, gt, cutoff, primary):
    """One vote per model. Only direct agreement counts, without optimizing tiers."""
    def priority(hit):
        snp = hit["SNP"]
        exact = sum(h["SNP"] == snp for h in leads)
        linked = exact
        for other in leads:
            peer = other["SNP"]
            if peer != snp:
                r2 = dosage_r2(gt[snp]["panel_calls"], gt[peer]["panel_calls"])[1]
                linked += r2 is not None and r2 >= cutoff
        return (-linked, -exact, hit["MODEL"] != primary, hit_order(hit))

    return min(leads, key=priority)


def local_intervals(parent, seeds, eligible, gt, pad, cutoff, bpea):
    """Cut only between seed neighborhoods, never through a protected interval or LD bridge."""
    ch, start, end = parent["CHR"], parent["Start"], parent["End"]

    def inside(h):
        return h["CHR"] == ch and start <= h["BP"] <= end

    override = parent["Override"]
    old = (override or {}).get("rep_snp") or min(filter(inside, eligible), key=hit_order)["SNP"]
    markers = sorted({(h["BP"], h["SNP"]) for h in seeds if inside(h)})
    cuts = []
    status = "FIXED_OVERRIDE" if override else "SINGLE"
    if not override:
        for (a, _), (b, _) in zip(markers, markers[1:]):
            if b - a <= pad:
                continue
            mid = (a + b) // 2
            left_end, right_start = min(a + pad, mid), max(b - pad, mid + 1)
            if any(c == ch and s < right_start and e > left_end for c, s, e in bpea):
                status = "REVIEW_BPEA"
                continue
            cuts.append((left_end, right_start))

    # One linked or unmeasurable pair blocks every cut it crosses, even across a third peak.
    maxima = {cut: [0., 0.] for cut in cuts}
    for (a, x), (b, y) in combinations(markers, 2):
        if not maxima:
            break
        crossed = [cut for cut in maxima if a <= cut[0] < b]
        if not crossed:
            continue
        panel, observed = (dosage_r2(gt[x][field], gt[y][field])[1]
                           for field in ("panel_calls", "observed_calls"))
        if panel is None or observed is None:
            status = "REVIEW_MISSING_LD"
        elif (panel >= cutoff) != (observed >= cutoff):
            status = "REVIEW_LD_DISAGREEMENT"
        elif panel >= cutoff:
            if status == "SINGLE":
                status = "KEEP_LINKED"
        else:
            for cut in crossed:
                mx = maxima[cut]
                mx[0], mx[1] = max(mx[0], panel), max(mx[1], observed)
            continue
        for cut in crossed:
            del maxima[cut]

    starts = [start] + [r for _, r in maxima]
    ends = [l for l, _ in maxima] + [end]
    if maxima:
        status = "SPLIT_LOW_LD"
    for i, (s, e) in enumerate(zip(starts, ends), 1):
        yield dict(parent, Start=s, End=e, Parent_Start=start, Parent_End=end, Parent_Rep_SNP=old,
                   Signal_Index=i, Signal_Count=len(starts), Signal_Status=status,
                   Max_Split_r2=max((v[0] for v in maxima.values()), default="NA"),
                   Max_Split_r2_Pheno=max((v[1] for v in maxima.values()), default="NA"))
