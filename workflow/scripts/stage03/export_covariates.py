#!/usr/bin/env python3
"""Stage 03: Export unified Q matrix and verified tool-specific covariate adapters."""
from __future__ import annotations

import argparse
import math
from pathlib import Path


def covariate_tables(fam_order, pcs_by_iid, num_pcs):
    """Tool adapters are positional. Use the same definition to export and check them."""
    cols = [f"PC{i}" for i in range(1, num_pcs + 1)]
    tables = {"pca_covariates.tsv": [["FID", "IID", *cols]],
              "q_emmax.txt": [], "q_gemma.txt": [],
              "q_rmvp.tsv": [cols], "q_gapit.tsv": [["Taxa", *cols]]}
    for fid, iid in fam_order:
        pcs = pcs_by_iid[iid]
        if len(pcs) != num_pcs or not all(math.isfinite(float(x)) for x in pcs):
            raise ValueError(f"Expected {num_pcs} finite PCs for {iid}")
        tables["pca_covariates.tsv"].append([fid, iid, *pcs])
        tables["q_emmax.txt"].append([fid, iid, "1", *pcs])
        tables["q_gemma.txt"].append(["1", *pcs])
        tables["q_rmvp.tsv"].append(pcs)
        tables["q_gapit.tsv"].append([iid, *pcs])
    return tables


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--eigenvec", required=True)
    p.add_argument("--fam", required=True)
    p.add_argument("--num-pcs", type=int, default=4)
    p.add_argument("--out-dir", required=True)
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    fam_order = []
    with open(args.fam, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                fam_order.append((parts[0], parts[1]))

    if args.num_pcs < 1 or not fam_order or len({iid for _, iid in fam_order}) != len(fam_order):
        raise ValueError("Positive PC count and unique nonempty FAM IIDs required")
    pcs_by_iid = {}
    with open(args.eigenvec, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            if len(parts) < 2 + args.num_pcs:
                raise ValueError(f"Too few PCs in {args.eigenvec}")
            fid, iid = parts[:2]
            pcs = parts[2 : 2 + args.num_pcs]
            if iid in pcs_by_iid or not all(math.isfinite(float(x)) for x in pcs):
                raise ValueError(f"Duplicate IID or non-finite PC in {args.eigenvec}: {iid}")
            pcs_by_iid[iid] = (fid, pcs)

    if {(fid, iid) for iid, (fid, _) in pcs_by_iid.items()} != set(fam_order):
        raise ValueError("PCA and clean FAM sample IDs differ")
    pcs_by_iid = {iid: pcs for iid, (_, pcs) in pcs_by_iid.items()}

    for name, rows in covariate_tables(fam_order, pcs_by_iid, args.num_pcs).items():
        tmp = out_dir / f"{name}.tmp"
        with tmp.open("w", encoding="utf-8") as stream:
            for row in rows:
                stream.write("\t".join(row) + "\n")
        tmp.replace(out_dir / name)

    print(f"[Stage03 covariates] Exported unified Q + adapters n={len(fam_order)} k={args.num_pcs}")


if __name__ == "__main__":
    main()
