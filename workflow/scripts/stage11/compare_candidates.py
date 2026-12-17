"""Exploratory, same-sample Q+K comparisons within each QTL."""
import csv
from collections import Counter
from itertools import permutations

import numpy as np


def shared_mask(mask, left, right, minimum):
    """After intersecting samples, drop small groups until both counts stabilize."""
    while True:
        keep = mask.copy()
        for labels in (left, right):
            counts = Counter(labels[mask])
            common = [k for k, n in counts.items() if k.startswith("Hap_") and n >= minimum]
            keep &= np.isin(labels, common)
        if np.array_equal(keep, mask):
            return keep
        mask = keep


def indicators(labels):
    return (labels[:, None] == np.unique(labels)[1:]).astype(float)


def increment(x, h):
    """Test only estimable extra dimensions. Never substitute these for the full block."""
    df = np.linalg.matrix_rank(np.column_stack([x, h])) - np.linalg.matrix_rank(x)
    residual = h - x @ np.linalg.lstsq(x, h, rcond=None)[0]
    basis, values, _ = np.linalg.svd(residual, full_matrices=False)
    if not df or values[df-1] < 1e-7:
        return None
    return basis[:, :df]


def write_pairs(path, trait, by_qtl, y, pcs, kin, minimum, get_peak, test):
    fields = ["Trait", "QTL_ID", "Gene_ID", "Other", "Model", "Marker", "N", "DF", "P", "Status"]
    with open(path, "x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for qtl, groups in by_qtl.items():
            if len(groups) < 2:
                continue
            marker, dosage = get_peak(qtl)
            for gene, other in permutations(groups, 2):
                a, b = groups[gene], groups[other]
                for mode in ("shared", "given_other", "extra_given_other",
                             "shared_peak_called", "given_peak", "extra_given_other_and_peak"):
                    use_peak = "peak" in mode
                    key = [trait, qtl, gene, other, mode, marker if use_peak else "NA"]
                    if use_peak and dosage is None:
                        writer.writerow(key + [0, "NA", "NA", "AMBIGUOUS_OR_MISSING_MARKER"])
                        continue
                    eligible = np.isfinite(y)
                    if use_peak:
                        eligible &= np.isfinite(dosage)
                    m = shared_mask(eligible, a, b, minimum)
                    n = int(m.sum())
                    h = indicators(a[m])
                    if n < 15 or not h.shape[1]:
                        writer.writerow(key + [n, "NA", "NA", "INSUFFICIENT_DATA"])
                        continue
                    condition_peak = mode in ("given_peak", "extra_given_other_and_peak")
                    if condition_peak and np.ptp(dosage[m]) == 0:
                        writer.writerow(key + [n, "NA", "NA", "MONOMORPHIC_MARKER"])
                        continue
                    x = np.column_stack([np.ones(n), pcs[m]])
                    if "other" in mode:
                        other_groups = indicators(b[m])
                        if not other_groups.shape[1]:
                            writer.writerow(key + [n, "NA", "NA", "MONOMORPHIC_OTHER"])
                            continue
                        x = np.column_stack([x, other_groups])
                    if condition_peak:
                        x = np.column_stack([x, dosage[m]])
                    if mode.startswith("extra_"):
                        h = increment(x, h)
                        if h is None:
                            writer.writerow(key + [n, "NA", "NA", "NOT_ESTIMABLE"])
                            continue
                    result = test(y[m], x, h, kin[np.ix_(m, m)])
                    p = result.p if result.status == "OK" else "NA"
                    writer.writerow(key + [n, result.df if result.df is not None else "NA", p, result.status])
