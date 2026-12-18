#!/usr/bin/env python3
"""Seeded REMMAX approximate scan, with typed genotypes matched to observations."""
from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np


def run_scan(bed, pheno, prefix, p_cut, seed):
    # Legacy GMAT versions still reference NumPy aliases removed in 1.24.
    for name, alias in (("int", int), ("float", float), ("bool", bool)):
        if name not in vars(np):
            setattr(np, name, alias)
    import random_pair as project_rp
    import gmat.remma.random_pair as gmat_rp
    gmat_rp.random_pair = project_rp.random_pair
    gmat_rp.random_pairAD = project_rp.random_pairAD

    from gmat.gmatrix import agmat
    from gmat.uvlmm.uvlmm_varcom import wemai_multi_gmat
    from gmat.remma import annotation_snp_pos
    from gmat.remma.remma_epiAA.remma_epiAA_approx import remma_epiAA_approx
    remma_epiAA_approx.__globals__["random_pair"] = project_rp.random_pair
    np.random.seed(seed)
    agmat(bed)
    ag = np.loadtxt(bed + ".agrm0")
    if not np.isfinite(ag).all():
        raise ValueError("nonfinite REMMAX kinship")
    gmat_lst = [ag, ag * ag]
    var_file = prefix + ".var.txt"
    wemai_multi_gmat(pheno, bed, gmat_lst, out_file=var_file)
    var_com = np.loadtxt(var_file)
    if not np.isfinite(var_com).all():
        raise ValueError("nonfinite REMMAX variance components")
    remma_epiAA_approx(pheno, bed, gmat_lst, var_com, p_cut=p_cut, out_file=prefix)
    results = [prefix + ext for ext in ("", ".txt", ".epiAA") if Path(prefix + ext).is_file()]
    if len(results) != 1:
        raise ValueError(f"expected one REMMAX result, found {results}")
    result = results[0]
    annotation_snp_pos(result, bed, p_cut=p_cut, dis=0)
    return result


def sample_ids(path):
    with path.open(encoding="utf-8") as fh:
        return [line.split()[:2] for line in fh if line.strip()]


def main():
    logging.basicConfig(level=logging.INFO)
    p = argparse.ArgumentParser()
    p.add_argument("bed_prefix")
    p.add_argument("pheno")
    p.add_argument("out_prefix", type=Path)
    p.add_argument("p_cut", type=float)
    p.add_argument("seed", type=int, nargs="?", default=2026)
    p.add_argument("--keep", required=True)
    p.add_argument("--plink", required=True)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.threads < 1:
        p.error("threads must be positive")
    if not 0 < args.p_cut <= 1:
        p.error("invalid REMMAX p_cut")

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    # Some GMAT builds require a phenotype for every FAM member and exit
    # successfully if one is missing. Avoid consuming files from earlier runs.
    # GMAT keeps file handles open. Use the node's scratch space so the shared
    # filesystem cannot leave pending-unlink files in the output directory.
    with tempfile.TemporaryDirectory(prefix="remmax-") as tmp:
        bed = str(Path(tmp) / "panel")
        # Remove variants that became monomorphic after phenotype subsetting.
        # Multiple-testing denominators still use the original panel size.
        subprocess.run([args.plink, "--bfile", args.bed_prefix, "--keep", args.keep,
                        "--mac", "1", "--make-bed", "--keep-allele-order", "--allow-extra-chr",
                        "--threads", str(args.threads), "--out", bed], check=True, stdout=subprocess.DEVNULL)
        if sample_ids(Path(bed + ".fam")) != sample_ids(Path(args.pheno)):
            raise ValueError("REMMAX FAM/phenotype mismatch")
        try:
            result = run_scan(bed, args.pheno, str(Path(tmp) / "epiAA"), args.p_cut, args.seed)
        except SystemExit as exc:
            raise RuntimeError(f"GMAT exited early ({exc.code})") from exc
        # Preserve the marker order for the raw zero-based GMAT indices.
        for src, suffix in ((result, ""), (Path(tmp) / "epiAA.var.txt", ".var.txt"),
                            (bed + ".bim", ".bim"), (result + ".anno", ".anno")):
            shutil.copyfile(src, str(args.out_prefix) + suffix)
    print("REMMAX_DONE", args.out_prefix)


if __name__ == "__main__":
    main()
