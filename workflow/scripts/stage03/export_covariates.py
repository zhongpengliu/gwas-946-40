#!/usr/bin/env python3
"""Stage 03: Export unified Q matrix and verified tool-specific covariate adapters."""
from __future__ import annotations

import argparse
import math
from pathlib import Path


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

    pc_cols = [f"PC{i}" for i in range(1, args.num_pcs + 1)]

    def write_atomic(fname: str, lines: list[str]):
        target = out_dir / fname
        tmp = out_dir / f"{fname}.tmp"
        tmp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        tmp.replace(target)

    # 1. Unified human-readable Q matrix
    uni = ["\t".join(["FID", "IID", *pc_cols])]
    for fid, iid in fam_order:
        uni.append("\t".join([fid, iid, *pcs_by_iid[iid]]))
    write_atomic("pca_covariates.tsv", uni)

    # 2. EMMAX format: FID IID 1 PC1..k (no header, intercept 1 required)
    emx = ["\t".join([fid, iid, "1", *pcs_by_iid[iid]]) for fid, iid in fam_order]
    write_atomic("q_emmax.txt", emx)

    # 3. GEMMA format: 1 PC1..k (no IDs, no header, intercept 1 required)
    gem = ["\t".join(["1", *pcs_by_iid[iid]]) for _, iid in fam_order]
    write_atomic("q_gemma.txt", gem)

    # 4. rMVP format: numeric PC1..k ONLY (no intercept 1, no Taxa; aligned to fam/vcf order)
    rmvp = ["\t".join(pc_cols)] + ["\t".join(pcs_by_iid[iid]) for _, iid in fam_order]
    write_atomic("q_rmvp.tsv", rmvp)

    # 5. GAPIT format: Taxa PC1..k (header required, paired with PCA.total=0)
    gapit = ["\t".join(["Taxa", *pc_cols])] + ["\t".join([iid, *pcs_by_iid[iid]]) for _, iid in fam_order]
    write_atomic("q_gapit.tsv", gapit)

    print(f"[Stage03 covariates] Exported unified Q + adapters n={len(fam_order)} k={args.num_pcs}")


if __name__ == "__main__":
    main()
