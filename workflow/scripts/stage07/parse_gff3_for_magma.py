#!/usr/bin/env python3
"""Stage 07: Build strand-aware MAGMA gene.loc (GENE CHR START STOP STRAND) from any rice GFF3."""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import canonical_gene_id, parse_rice_chrom, read_chrom_map


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gff3", required=True)
    p.add_argument("--chrom-map", default="")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    cmap = read_chrom_map(args.chrom_map) if args.chrom_map else {}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    n = 0
    seen = set()
    with open(args.gff3, encoding="utf-8", errors="replace") as fh, tmp.open("w", encoding="utf-8") as gh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] != "gene":
                continue
            chrom = parse_rice_chrom(ps[0], cmap)
            if chrom is None:
                continue
            m = re.search(r"ID=([^;\s]+)", ps[8])
            if not m:
                continue
            gid = canonical_gene_id(m.group(1))
            if not gid or gid in seen:
                continue
            seen.add(gid)
            strand = ps[6] if ps[6] in ("+", "-") else "+"
            gh.write(f"{gid}\t{chrom}\t{ps[3]}\t{ps[4]}\t{strand}\n")
            n += 1
    if not n:
        raise ValueError("No nuclear genes matched the GFF3 and chrom_map")
    tmp.replace(out)
    print(f"[Stage07 MAGMA gene.loc] wrote {n} strand-aware genes -> {out}")


if __name__ == "__main__":
    main()
