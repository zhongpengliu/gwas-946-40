#!/usr/bin/env python3
"""Stage 05/06: Build Fast3VmrMLM / BLUPmrMLM phenotype CSV aligned to PLINK .fam order."""
from __future__ import annotations

import csv
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: prep_fast3_pheno.py <fam> <traits.clean.tsv> <trait[,trait2]> <out.csv>")
    fam_path, traits_path, trait_spec, out_path = sys.argv[1:5]
    traits = [t.strip() for t in trait_spec.split(",") if t.strip()]
    with open(fam_path, encoding="utf-8") as fh:
        iids = [line.split()[1] for line in fh if line.strip()]
    if not iids or len(iids) != len(set(iids)):
        raise ValueError("Empty or duplicated FAM IDs")
    rows = {}
    with open(traits_path, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        if not {"Taxa", *traits}.issubset(r.fieldnames or []):
            raise ValueError(f"Missing phenotype columns for {traits}")
        for row in r:
            if not row["Taxa"] or row["Taxa"] in rows:
                raise ValueError("Missing or duplicated phenotype IDs")
            rows[row["Taxa"]] = row
    if set(iids) - rows.keys():
        raise ValueError("Phenotype table lacks FAM IDs")
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["<Phenotype>", *traits])
        for iid in iids:
            rec = rows[iid]
            w.writerow([iid, *[rec[t] for t in traits]])
    tmp.replace(out)
    print(f"wrote {out} n={len(iids)} traits={','.join(traits)}")


if __name__ == "__main__":
    main()
