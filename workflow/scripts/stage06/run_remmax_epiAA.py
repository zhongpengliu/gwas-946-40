#!/usr/bin/env python3
"""Stage 06: Seeded REMMAX AA epistasis approximate scan via gmat."""
from __future__ import annotations

import logging
import os
import sys
from pathlib import Path
import numpy as np

logging.basicConfig(level=logging.INFO)
for _n, _a in (("int", int), ("float", float), ("bool", bool)):
    if not hasattr(np, _n):
        setattr(np, _n, _a)


def main():
    if len(sys.argv) < 5:
        sys.exit("Usage: run_remmax_epiAA.py <bed_prefix> <pheno.txt> <out_prefix> <p_cut> [seed=2026]")
    bed, pheno, out_prefix, p_cut = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    seed = int(sys.argv[5]) if len(sys.argv) >= 6 else 2026
    np.random.seed(seed)

    here = str(Path(__file__).resolve().parent)
    if here not in sys.path:
        sys.path.insert(0, here)
    import random_pair as project_rp
    import gmat.remma.random_pair as gmat_rp
    gmat_rp.random_pair = project_rp.random_pair
    gmat_rp.random_pairAD = project_rp.random_pairAD

    from gmat.gmatrix import agmat
    from gmat.uvlmm.uvlmm_varcom import wemai_multi_gmat
    from gmat.remma import annotation_snp_pos
    from gmat.remma.remma_epiAA.remma_epiAA_approx import remma_epiAA_approx
    remma_epiAA_approx.__globals__["random_pair"] = project_rp.random_pair

    os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
    stale = out_prefix + ".random_pair"
    if os.path.isfile(stale):
        os.remove(stale)

    agmat(bed)
    ag = np.loadtxt(bed + ".agrm0")
    gmat_lst = [ag, ag * ag]
    var_file = out_prefix + ".var.txt"
    wemai_multi_gmat(pheno, bed, gmat_lst, out_file=var_file)
    var_com = np.loadtxt(var_file)
    remma_epiAA_approx(pheno, bed, gmat_lst, var_com, p_cut=p_cut, out_file=out_prefix)

    cand = [out_prefix, out_prefix + ".txt", out_prefix + ".epiAA"]
    res = next((c for c in cand if os.path.isfile(c)), None)
    if res is None:
        raise SystemExit(f"REMMAX output missing around {out_prefix}")
    annotation_snp_pos(res, bed, p_cut=p_cut, dis=0)
    print("REMMAX_DONE", res)


if __name__ == "__main__":
    main()
