#!/usr/bin/env python3
"""Stage 06: Export REMMAX phenotype file (FID IID 1 trait)."""
from __future__ import annotations

import csv
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: prep_remmax_pheno.py <fam> <traits.clean.tsv> <trait> <out.txt>")
    fam_p, phe_p, tr, out_p = sys.argv[1:5]
    rows = {r["Taxa"]: r[tr] for r in csv.DictReader(open(phe_p, newline="", encoding="utf-8"), delimiter="\t")}
    tmp = Path(out_p + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    with open(fam_p, encoding="utf-8") as f, tmp.open("w", encoding="utf-8") as g:
        for line in f:
            p = line.split()
            if len(p) >= 2:
                g.write(f"{p[0]}\t{p[1]}\t1\t{rows[p[1]]}\n")
    tmp.replace(out_p)


if __name__ == "__main__":
    main()
