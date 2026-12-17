#!/usr/bin/env python3
"""Stage05 QTN only. Align to FAM, subtract the observed mean and keep NA."""
from __future__ import annotations

import csv
from decimal import Decimal
import math
import sys
from pathlib import Path


def center_qtn(rows, iids, trait):
    # Fast3's iterative estimates can depend on a constant offset. Use decimal
    # differences before converting to double, keeping the original units.
    observed = {iid: Decimal(rows[iid][trait]) for iid in iids if rows[iid][trait] != "NA"}
    if not all(v.is_finite() for v in observed.values()) or len(set(observed.values())) < 2:
        raise ValueError(f"Fast3 requires finite, variable observations for {trait}")
    n = len(observed)
    total = sum(observed.values())
    for iid, value in observed.items():
        centered = float((n * value - total) / n)
        if not math.isfinite(centered):
            raise ValueError(f"Centered value out of range for {trait}, sample {iid}")
        rows[iid][trait] = repr(centered)
    print(f"Fast3 QTN centered {trait} n={n} mean={total / n}")


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: prep_fast3_pheno.py <fam> <traits.clean.tsv> <trait[,trait2]> <out.csv>")
    fam_path, traits_path, trait_spec, out_path = sys.argv[1:5]
    traits = [t.strip() for t in trait_spec.split(",") if t.strip()]
    if not traits or len(set(traits)) != len(traits):
        raise ValueError("Empty or duplicated trait names")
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
    for trait in traits:
        center_qtn(rows, iids, trait)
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
