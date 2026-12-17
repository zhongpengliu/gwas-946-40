#!/usr/bin/env python3
"""Match GMAT phenotypes and the PLINK keep list in input FAM order."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fam", type=Path)
    parser.add_argument("traits", type=Path)
    parser.add_argument("trait")
    parser.add_argument("out", type=Path)
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()

    rows = {}
    with args.traits.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            iid = row["Taxa"]
            if not iid or iid in rows:
                raise ValueError(f"missing or duplicate phenotype IID {iid!r}")
            rows[iid] = row[args.trait].strip()

    seen = set()
    kept = []
    with args.fam.open(encoding="utf-8") as fh:
        for line in fh:
            fid, iid = line.split()[:2]
            if iid in seen or iid not in rows:
                raise ValueError(f"unmatched or duplicate FAM IID {iid!r}")
            seen.add(iid)
            value = rows[iid]
            if value.lower() in ("", "na", "nan"):
                continue
            if not math.isfinite(float(value)):
                raise ValueError(f"non-finite phenotype for {iid!r}")
            kept.append((fid, iid, value))
    if len({float(val) for _, _, val in kept}) < 2:
        raise ValueError("REMMAX needs nonconstant, observed phenotypes")
    if len(kept) != len(seen) and not args.keep:
        raise ValueError("use --keep to subset the genotypes to observed phenotypes")
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text("".join(f"{fid}\t{iid}\t1\t{val}\n" for fid, iid, val in kept), encoding="utf-8")
    if args.keep:
        args.keep.write_text("".join(f"{fid}\t{iid}\n" for fid, iid, _ in kept), encoding="utf-8")
    print(f"[REMMAX] {len(kept)}/{len(seen)} nonmissing phenotypes")


if __name__ == "__main__":
    main()
