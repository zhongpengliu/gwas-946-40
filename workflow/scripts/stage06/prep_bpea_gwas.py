#!/usr/bin/env python3
"""Stage 06: Convert standardized Stage 04 GWAS TSV to BPEA (marker_id, pvalue) table."""
from __future__ import annotations

import csv
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: prep_bpea_gwas.py <std_gwas.tsv> <out_bpea.tsv>")
    inp, outp = sys.argv[1:3]
    out = Path(outp)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    n = 0
    with open(inp, newline="", encoding="utf-8") as fh, tmp.open("w", newline="", encoding="utf-8") as gh:
        r = csv.DictReader(fh, delimiter="\t")
        if not {"SNP", "P"}.issubset(r.fieldnames or []):
            raise ValueError("invalid Stage 04 GWAS schema")
        w = csv.writer(gh, delimiter="\t", lineterminator="\n")
        w.writerow(["marker_id", "pvalue"])
        for row in r:
            snp, pv = row.get("SNP", ""), row.get("P", "")
            if snp and pv not in ("", "NA", "nan", None):
                if not 0 <= float(pv) <= 1:
                    raise ValueError(f"invalid GWAS P for {snp}")
                w.writerow([snp, pv])
                n += 1
    if not n:
        raise ValueError("no valid BPEA GWAS markers")
    tmp.replace(out)
    print(f"[Stage06 BPEA prep] wrote {n} markers -> {out}")


if __name__ == "__main__":
    main()
