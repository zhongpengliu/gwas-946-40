"""Sensitivity to missing genotypes. Never use these results to rank candidates."""

import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import t as student_t


def sample_rates(path, ids):
    """PLINK --missing reports rounded F_MISS. Use the two integer counts."""
    rates = {}
    with Path(path).open() as stream:
        header = next(stream, "").split()
        if not {"IID", "N_MISS", "N_GENO"} <= set(header):
            raise ValueError("Missing PLINK sample counts")
        for line in stream:
            row = dict(zip(header, line.split(), strict=True))
            iid = row["IID"]
            missing, total = int(row["N_MISS"]), int(row["N_GENO"])
            if iid in rates or not 0 <= missing <= total or total == 0:
                raise ValueError("Invalid or duplicate PLINK sample counts")
            rates[iid] = (total - missing) / total
    if set(rates) != set(ids) or len(rates) != len(ids):
        raise ValueError("Call-rate samples differ from panel")
    return rates


# Diagnostic thresholds only. Never feed these subsets back to the discovery or ranking code.
FLANK_BP = 20000
MIN_FLANK_DP = 6
MIN_CALL_RATE = 0.95
SUMMARY = """QTL_ID Gene_ID Extraction_Region Full_Untyped_Status Full_Untyped_P Trigger Subset Stratum N_Pheno N_Untyped N_Partial
N_Het N_Rare N_Depth_Missing N_Other N_Eligible N_QK Groups Status QK_P N_Reference Reference_Status
Reference_QK_P Pair_A Pair_B N_A N_B Delta_B_minus_A CI95_Low CI95_High""".split()
SAMPLES = """QTL_ID Gene_ID Taxa Subpop Hap_Group Call_Rate Gene_Sites Gene_DP Left_Sites
Left_DP Right_Sites Right_DP High_Depth""".split()


def review_reason(untyped, n, p):
    flags = []
    if n and untyped / n > 0.10:
        flags.append("UNTYPED_FRACTION")
    if math.isfinite(p) and p < 0.05:
        flags.append("UNTYPED_ASSOCIATION")
    return ",".join(flags) or "NONE"


def pair_effect(samples, labels, phe, pair, minimum):
    # Unadjusted Welch interval for a fixed pair. Never select groups using their phenotype means.
    a, b = [[phe[s] for s in samples if labels[s] == group] for group in pair]
    effect = dict(
        Pair_A=pair[0],
        Pair_B=pair[1],
        N_A=len(a),
        N_B=len(b),
        Delta_B_minus_A="NA",
        CI95_Low="NA",
        CI95_High="NA",
    )
    if min(len(a), len(b)) < max(2, minimum):
        return effect
    x, y = np.var(a, ddof=1) / len(a), np.var(b, ddof=1) / len(b)
    delta = float(np.mean(b) - np.mean(a))
    effect["Delta_B_minus_A"] = delta
    if x + y > 0:
        df = (x + y) ** 2 / (x * x / (len(a) - 1) + y * y / (len(b) - 1))
        margin = student_t.ppf(0.975, df) * math.sqrt(x + y)
        effect.update(CI95_Low=delta - margin, CI95_High=delta + margin)
    return effect


def review_gene(target, record, ids, phe, labels, pop, rates, pcs, kin, minimum, test, depths):
    """Compare the same haplotype labels before and after filtering. P values are exploratory."""
    idx = {s: i for i, s in enumerate(ids)}
    measured = [s for s in ids if math.isfinite(phe.get(s, math.nan))]
    key = {k: target[k] for k in ("QTL_ID", "Gene_ID")}
    trigger = review_reason(record["N_Untyped_Pheno"], len(measured), record["Untyped_Sensitivity_QK_P"])
    missing_p = record["Untyped_Sensitivity_QK_P"]
    key_summary = dict(
        key,
        Full_Untyped_Status=record["Untyped_Test_Status"],
        Full_Untyped_P=missing_p if math.isfinite(missing_p) else "NA",
    )
    counts = Counter(labels[s] for s in measured)
    major = sorted(g for g, n in counts.items() if g.startswith("Hap_") and n >= minimum)
    if (",".join(major) or "None") != record["Hap_List"] or counts["Untyped"] != record["N_Untyped_Pheno"]:
        raise ValueError("Diagnostic and formal haplotype groups disagree")
    common = sorted(major, key=lambda g: (-counts[g], g))
    pair = (common + ["NA", "NA"])[:2]
    samples, high = [], []
    if trigger != "NONE":
        for s in measured:
            sample = dict(key, Taxa=s, Subpop=pop[s], Hap_Group=labels[s], Call_Rate=rates[s])
            for part, observations in zip(("Gene", "Left", "Right"), depths or ({}, {}, {}), strict=True):
                n, dp = observations.get(s, (0, None))
                sample[part + "_Sites"] = n
                sample[part + "_DP"] = dp if dp is not None else "NA"
            sample["High_Depth"] = "NA"
            if sample["Left_Sites"] and sample["Right_Sites"]:
                ok = rates[s] >= MIN_CALL_RATE and min(sample["Left_DP"], sample["Right_DP"]) >= MIN_FLANK_DP
                sample["High_Depth"] = "YES" if ok else "NO"
                if ok:
                    high.append(s)
            samples.append(sample)

    no_depth = record["Depth_Status"] in ("NO_VARIANTS", "FORMAT_DP_ABSENT", "NO_OBSERVED_DP")

    def contrast(members, groups):
        sids = [s for s in members if labels[s] in groups]
        n = len(sids)
        if no_depth:
            return n, record["Depth_Status"], "NA"
        if len(groups) < 2 or n < 15:
            return n, "INSUFFICIENT_GROUPS" if len(groups) < 2 else "INSUFFICIENT_DATA", "NA"
        if members is measured and groups == major and "hap_test" in record:
            fit = record["hap_test"]
        else:
            take = [idx[s] for s in sids]
            x = np.column_stack([np.ones(n), pcs[take]])
            h = np.array([[labels[s] == g for g in groups[1:]] for s in sids], dtype=float)
            fit = test(np.array([phe[s] for s in sids]), x, h, kin[np.ix_(take, take)])
        return n, fit.status, fit.p if fit.status == "OK" else "NA"

    subsets = [("ALL", "All", measured)]
    if trigger != "NONE":
        subsets.append(("HIGH_DEPTH", "All", high))
        subsets += [
            ("SUBPOP", label, [s for s in measured if pop[s] == label])
            for label in sorted({pop[s] for s in measured})
        ]
    rows = []
    reference = {}
    for scope, stratum, members in subsets:
        c = Counter(labels[s] for s in members)
        groups = [g for g in major if c[g] >= minimum]
        if tuple(groups) not in reference:
            reference[tuple(groups)] = contrast(measured, groups)
        n0, initial, p0 = reference[tuple(groups)]
        n, status, p = (n0, initial, p0) if scope == "ALL" else contrast(members, groups)
        if scope == "HIGH_DEPTH" and not no_depth and not any(r["High_Depth"] != "NA" for r in samples):
            status = "NO_FLANK_DEPTH"
        rows.append(
            dict(
                key_summary,
                Extraction_Region=record["Extraction_Region"],
                Trigger=trigger,
                Subset=scope,
                Stratum=stratum,
                N_Pheno=len(members),
                N_Untyped=c["Untyped"],
                N_Partial=c["Partial_Missing"],
                N_Het=c["Heterozygous"],
                N_Rare=c["Other_Rare"],
                N_Depth_Missing=c["Depth_Missing"],
                N_Other=c["No_Variants"],
                N_Eligible=sum(c[g] for g in major),
                N_QK=n,
                Groups=",".join(groups) or "None",
                Status=status,
                QK_P=p,
                N_Reference=n0,
                Reference_Status=initial,
                Reference_QK_P=p0,
                **pair_effect(members, labels, phe, pair, minimum),
            )
        )
    return rows, samples


def write_review(path, fields, source, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, [*source, *fields], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({**source, **row})
