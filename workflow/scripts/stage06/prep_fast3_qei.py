#!/usr/bin/env python3
"""Build Fast3VmrMLM QEI input for distinct, observed environment columns."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: prep_fast3_qei.py <fam> <traits.clean.tsv> <trait1,trait2,...> <out_phe_qei.csv>")
    fam_path, traits_path, trait_spec, out_path = sys.argv[1:5]
    traits = [t.strip() for t in trait_spec.split(",")]
    if len(traits) < 2 or "" in traits or len(set(traits)) != len(traits):
        sys.exit("QEI requires at least 2 distinct environment trait columns.")

    with open(fam_path, encoding="utf-8") as fh:
        iids = [line.split()[1] for line in fh if line.strip()]
    if len(set(iids)) != len(iids):
        sys.exit("duplicate FAM IID")
    rows = {}
    with open(traits_path, newline="", encoding="utf-8") as fh:
        data = csv.DictReader(fh, delimiter="\t")
        for col in ["Taxa", *traits]:
            if (data.fieldnames or []).count(col) != 1:
                sys.exit(f"missing or ambiguous phenotype column {col}")
        for row in data:
            iid = row["Taxa"]
            if not iid or iid in rows:
                sys.exit(f"missing or duplicate phenotype IID {iid!r}")
            rows[iid] = row

    observed = {t: set() for t in traits}
    table = []
    for iid in iids:
        vals = []
        for t in traits:
            v = rows[iid][t].strip()
            if v.lower() in ("", "na", "nan"):
                vals.append("NA")
            else:
                if not math.isfinite(float(v)):
                    sys.exit(f"non-finite phenotype for {iid} in {t}")
                observed[t].add(float(v))
                vals.append(v)
        table.append([iid, *vals])
    for t in traits:
        if len(observed[t]) < 2:
            sys.exit(f"unobserved or constant QEI environment {t}")

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["<Phenotype>", *traits])
        w.writerows(table)
    tmp.replace(out)
    print(f"[Stage06 prep_fast3_qei] wrote {out} n_samples={len(iids)} n_env={len(traits)}")


if __name__ == "__main__":
    main()
