#!/usr/bin/env python3
"""Stage 07: Build strand-aware MAGMA gene.loc (GENE CHR START STOP STRAND) from MSU7 GFF3."""
from __future__ import annotations

import argparse
import re
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gff3", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    n = 0
    seen = set()
    with open(args.gff3, encoding="utf-8") as fh, tmp.open("w", encoding="utf-8") as gh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] != "gene":
                continue
            chrom = ps[0].replace("Chr", "").replace("chr", "")
            if not chrom.isdigit():
                continue
            m = re.search(r"ID=([^;\s]+)", ps[8])
            if not m:
                continue
            gid = m.group(1)
            if gid in seen:
                continue
            seen.add(gid)
            strand = ps[6] if ps[6] in ("+", "-") else "+"
            gh.write(f"{gid}\t{chrom}\t{ps[3]}\t{ps[4]}\t{strand}\n")
            n += 1
    tmp.replace(out)
    print(f"[Stage07 MAGMA gene.loc] wrote {n} strand-aware genes -> {out}")


if __name__ == "__main__":
    main()
