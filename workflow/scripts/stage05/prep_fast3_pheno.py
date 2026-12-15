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
    iids = [line.split()[1] for line in open(fam_path, encoding="utf-8") if line.strip()]
    rows = {}
    with open(traits_path, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            rows[row["Taxa"]] = row
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["<Phenotype>", *traits])
        for iid in iids:
            rec = rows.get(iid, {})
            w.writerow([iid, *[rec.get(t, "") for t in traits]])
    tmp.replace(out)
    print(f"wrote {out} n={len(iids)} traits={','.join(traits)}")


if __name__ == "__main__":
    main()
