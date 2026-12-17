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
    seen = set()
    hdr = None
    with open(args.genes_out, encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if hdr is None:
                hdr = fields
                if len(hdr) != len(set(hdr)) or not {"GENE", "P"} <= set(hdr):
                    raise ValueError("Expected unique MAGMA columns including GENE and P")
                gene_idx, p_idx = hdr.index("GENE"), hdr.index("P")
                continue
            if len(fields) != len(hdr) or fields[gene_idx] in seen:
                raise ValueError(f"Malformed or duplicate MAGMA gene on line {line_no}")
            seen.add(fields[gene_idx])
            try:
                pv = float(fields[p_idx])
            except ValueError as exc:
                raise ValueError(f"Non-numeric MAGMA P on line {line_no}") from exc
            if not 0 <= pv <= 1:
                raise ValueError(f"Invalid MAGMA P on line {line_no}: {pv}")
            rows.append((pv, fields))
    if not rows:
        raise ValueError("No MAGMA gene tests available for correction")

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
        gh.write("\t".join(hdr + ["BH_FDR"]) + "\n")
        for idx, (_, ps) in enumerate(rows):
            gh.write("\t".join(ps + [repr(fdrs[idx])]) + "\n")
    tmp.replace(out)
    print(f"[Stage07 MAGMA FDR] genes={m} fdr<0.05={sum(x < 0.05 for x in fdrs)}")


if __name__ == "__main__":
    main()
