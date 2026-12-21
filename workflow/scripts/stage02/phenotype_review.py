"""Review quantitative columns without filling, deleting or rescaling measurements."""

from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import csv
import math
import statistics

PAIR_FIELDS = "Trait_A Trait_B N_Joint N_Equal Equal_Fraction Pearson_r Review".split()
CELL_FIELDS = "Taxa Trait Value Review".split()


def compare(left, right):
    # Both columns are already in the same sample order. Never count two missing cells as equal.
    pairs = [(x, y) for x, y in zip(left, right, strict=True) if x is not None and y is not None]
    n = len(pairs)
    equal = sum(x == y for x, y in pairs)
    r = None
    if n >= 3:
        x, y = zip(*pairs, strict=True)
        if min(x) != max(x) and min(y) != max(y):
            # Scale only the diagnostic to avoid overflow when computing the correlation.
            a, b = max(map(abs, x)), max(map(abs, y))
            try:
                r = statistics.correlation([u / a for u in x], [v / b for v in y])
            except statistics.StatisticsError:
                pass
    flags = []
    if n < 20:
        flags.append("LIMITED_OVERLAP")
    if n >= 3 and equal / n > 0.5:
        flags.append("NEAR_IDENTICAL")
    if r is not None and math.isfinite(r):
        if abs(r) > 0.99:
            flags.append("HIGH_CORRELATION")
    else:
        r = "NA"
        flags.append("R_NOT_ESTIMABLE")
    return n, equal, equal / n if n else "NA", r, ",".join(flags) or "NONE"


def review_values(taxa, name, values):
    observed = [v for v in values if v is not None]
    quartiles = statistics.quantiles(observed, method="inclusive") if len(observed) >= 4 else None
    for sample, value in zip(taxa, values, strict=True):
        if value is None:
            continue
        reasons = []
        if value == 0:
            reasons.append("ZERO")
        if value in (-9, -99, -999):
            reasons.append("POSSIBLE_MISSING_CODE")
        if quartiles:
            q1, _, q3 = quartiles
            if q1 < q3 and not q1 - 3 * (q3 - q1) <= value <= q3 + 3 * (q3 - q1):
                reasons.append("OUTER_FENCE")
        if reasons:
            yield sample, name, value, ",".join(reasons)


def review(out, taxa, columns, workers=1):
    """Write two review tables. Input is a mapping of names to aligned numbers or None."""
    if any(len(col) != len(taxa) for col in columns.values()):
        raise ValueError("Review columns must use the same sample order")
    counts = {t: dict(n_review_pairs=0, n_review_cells=0) for t in columns}
    with (out / "Measurement_Review.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(CELL_FIELDS)
        for t, col in columns.items():
            for row in review_values(taxa, t, col):
                counts[t]["n_review_cells"] += 1
                writer.writerow(row)

    def pair(ab):
        a, b = ab
        return a, b, *compare(columns[a], columns[b])

    with (out / "Trait_Pairs.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(PAIR_FIELDS)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for row in pool.map(pair, combinations(columns, 2)):
                writer.writerow(row)
                if row[-1] != "NONE":
                    for t in row[:2]:
                        counts[t]["n_review_pairs"] += 1
                    print("Review phenotype columns", row[0], row[1], row[-1])
    return counts
