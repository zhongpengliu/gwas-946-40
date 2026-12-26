"""Reject empty intervals, lost or reordered variants and reference errors after SnpEff."""
from bisect import bisect_left
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path
import sys


def sites(path):
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) < 8 or any(code in fields[7] for code in
                                      ("ERROR_CHROMOSOME_NOT_FOUND", "ERROR_OUT_OF_CHROMOSOME_RANGE")):
                raise ValueError(f"Invalid SnpEff record at {path}: {fields[:3]}")
            yield tuple(fields[:5])


def validate(bed, source, annotated):
    positions = defaultdict(list)
    for before, after in zip_longest(sites(source), sites(annotated)):
        if before != after:
            raise ValueError(f"SnpEff changed the variant list: {before}, {after}")
        positions[before[0]].append(int(before[1]))
    for bp in positions.values():
        bp.sort()
    for row in Path(bed).read_text().splitlines():
        if row.startswith("#") or not row.strip():
            continue
        chrom, left, right = row.split()[:3]
        bp = positions[chrom]
        i = bisect_left(bp, int(left)+1)
        if i >= len(bp) or bp[i] > int(right):
            raise ValueError(f"No variants for Tier 1/2 BED interval: {row}")


if __name__ == "__main__":
    validate(*sys.argv[1:])
