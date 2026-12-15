#!/usr/bin/env python3
"""Stage 06: Build multi-environment Fast3VmrMLM QEI phenotype CSV aligned to PLINK .fam order."""
from __future__ import annotations

import csv
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: prep_fast3_qei.py <fam> <traits.clean.tsv> <trait1,trait2,...> <out_phe_qei.csv>")
    fam_path, traits_path, trait_spec, out_path = sys.argv[1:5]
    traits = [t.strip() for t in trait_spec.split(",") if t.strip()]
    if len(traits) < 2:
        sys.exit("ERROR: QEI requires at least 2 environment trait columns.")

    iids = [line.split()[1] for line in open(fam_path, encoding="utf-8") if line.strip()]
    rows = {}
    with open(traits_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows[row["Taxa"]] = row

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["<Phenotype>", *traits])
        for iid in iids:
            rec = rows.get(iid, {})
            vals = []
            for t in traits:
                v = str(rec.get(t, "")).strip()
                vals.append("NA" if v in ("", "NA", "NaN", "nan") else v)
            w.writerow([iid, *vals])
    tmp.replace(out)
    print(f"[Stage06 prep_fast3_qei] wrote {out} n_samples={len(iids)} n_env={len(traits)}")


if __name__ == "__main__":
    main()
