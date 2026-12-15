#!/usr/bin/env python3
"""Stage 07: Parse magma.genes.out, compute BH-FDR, and write atomic TSV."""
from __future__ import annotations

import argparse
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--genes-out", required=True)
    p.add_argument("--out-tsv", required=True)
    args = p.parse_args()

    rows = []
    with open(args.genes_out, encoding="utf-8") as fh:
        hdr = None
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            ps = s.split()
            if hdr is None:
                hdr = ps
                continue
            p_idx = hdr.index("P") if "P" in hdr else len(ps) - 1
            try:
                pv = float(ps[p_idx])
            except Exception:
                pv = 1.0
            rows.append((pv, ps))

    m = len(rows)
    indexed = sorted(enumerate(rows), key=lambda x: x[1][0])
    fdrs = [1.0] * m
    prev = 1.0
    for rank_rev in range(m - 1, -1, -1):
        orig_idx, (pv, _) = indexed[rank_rev]
        val = min(prev, (pv * m) / (rank_rev + 1))
        prev = val
        fdrs[orig_idx] = val

    out = Path(args.out_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", encoding="utf-8") as gh:
        gh.write("\t".join((hdr or ["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]) + ["BH_FDR"]) + "\n")
        for idx, (_, ps) in enumerate(rows):
            gh.write("\t".join(ps + [f"{fdrs[idx]:.6e}"]) + "\n")
    tmp.replace(out)
    print(f"[Stage07 MAGMA FDR] genes={m} fdr<0.05={sum(x < 0.05 for x in fdrs)}")


if __name__ == "__main__":
    main()
