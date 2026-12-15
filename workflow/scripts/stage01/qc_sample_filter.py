#!/usr/bin/env python3
"""Stage 01: Decoupled sample QC combining missingness, heterozygosity, and completeness-prioritized IBD clone dedup."""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--imiss", required=True)
    p.add_argument("--het", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--completeness", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--max-missing", type=float, default=0.20)
    p.add_argument("--het-sd-fold", type=float, default=3.0)
    p.add_argument("--het-hard-max", type=str, default="None")
    p.add_argument("--pihat-min", type=float, default=0.98)
    p.add_argument("--enable-filter", type=str, default="true")
    return p.parse_args()


def main():
    args = parse_args()
    enable_filter = args.enable_filter.lower() in ("true", "1", "yes")
    hard_max = None if args.het_hard_max in ("None", "null", "") else float(args.het_hard_max)

    pheno_comp = {}
    with open(args.completeness, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pheno_comp[row["Sample"]] = int(row["n_non_missing_envs"])

    samples_order = []
    fmiss = {}
    with open(args.imiss, encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            key = (parts[0], parts[1])
            samples_order.append(key)
            fmiss[key] = float(parts[-1])

    het_rate = {}
    with open(args.het, encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            key = (parts[0], parts[1])
            o_hom = float(parts[2])
            n_nm = float(parts[4])
            het_rate[key] = (n_nm - o_hom) / n_nm if n_nm > 0 else 0.0

    vals = [het_rate.get(k, 0.0) for k in samples_order]
    n = len(vals)
    mean_h = sum(vals) / n if n else 0.0
    sd_h = math.sqrt(sum((x - mean_h) ** 2 for x in vals) / (n - 1)) if n > 1 else 0.0
    cutoff_h = mean_h + args.het_sd_fold * sd_h
    if hard_max is not None:
        cutoff_h = min(cutoff_h, hard_max)

    fail_miss = {k for k in samples_order if fmiss[k] > args.max_missing}
    fail_het = {k for k in samples_order if het_rate.get(k, 0.0) > cutoff_h}

    adj = defaultdict(set)
    max_pihat = defaultdict(float)
    if Path(args.genome).exists():
        with open(args.genome, encoding="utf-8") as fh:
            header = fh.readline().split()
            pihat_idx = header.index("PI_HAT") if "PI_HAT" in header else 9
            for line in fh:
                parts = line.split()
                if not parts:
                    continue
                pihat = float(parts[pihat_idx])
                if pihat < args.pihat_min:
                    continue
                k1 = (parts[0], parts[1])
                k2 = (parts[2], parts[3])
                max_pihat[k1] = max(max_pihat[k1], pihat)
                max_pihat[k2] = max(max_pihat[k2], pihat)
                if k1 not in fail_miss and k1 not in fail_het and k2 not in fail_miss and k2 not in fail_het:
                    adj[k1].add(k2)
                    adj[k2].add(k1)

    # Greedy dedup: drop fewer non-missing envs FIRST, then higher geno missingness, higher het, higher degree
    fail_pihat = set()
    while any(len(nei) > 0 for nei in adj.values()):
        candidates = [u for u, nei in adj.items() if len(nei) > 0]
        worst = max(
            candidates,
            key=lambda u: (
                -pheno_comp.get(u[1], 0),
                len(adj[u]),
                fmiss.get(u, 0.0),
                het_rate.get(u, 0.0),
                u[1],
            ),
        )
        fail_pihat.add(worst)
        for v in list(adj[worst]):
            adj[v].discard(worst)
        adj[worst].clear()

    prefix = Path(args.out_prefix)

    def write_pairs(path, keyset):
        tmp = Path(str(path) + ".tmp")
        with tmp.open("w", encoding="utf-8") as out:
            for k in samples_order:
                if k in keyset:
                    out.write(f"{k[0]}\t{k[1]}\n")
        tmp.replace(path)

    write_pairs(f"{prefix}.fail_missing.samples", fail_miss)
    write_pairs(f"{prefix}.fail_het.samples", fail_het)
    write_pairs(f"{prefix}.fail_pihat.samples", fail_pihat)

    all_fail = (fail_miss | fail_het | fail_pihat) if enable_filter else set()
    write_pairs(f"{prefix}.fail.samples", all_fail)
    clean_keep = [k for k in samples_order if k not in all_fail]
    tmp_ck = Path(f"{prefix}.clean.samples.list.tmp")
    with tmp_ck.open("w", encoding="utf-8") as out:
        for k in clean_keep:
            out.write(f"{k[0]}\t{k[1]}\n")
    tmp_ck.replace(f"{prefix}.clean.samples.list")

    Path(f"{prefix}.het_cutoff.txt").write_text(f"{cutoff_h:.6f}\n", encoding="utf-8")

    tmp_sum = Path(f"{prefix}.sample_qc_summary.tsv.tmp")
    with tmp_sum.open("w", encoding="utf-8") as out:
        out.write("FID\tIID\tN_PHENO_ENVS\tF_MISS\tHET\tMAX_PIHAT\tFAIL_MISSING\tFAIL_HET\tFAIL_PIHAT\tREMOVED\n")
        for k in samples_order:
            out.write(
                f"{k[0]}\t{k[1]}\t{pheno_comp.get(k[1], 0)}\t{fmiss[k]:.6f}\t"
                f"{het_rate.get(k, 0.0):.6f}\t{max_pihat.get(k, 0.0):.4f}\t"
                f"{1 if k in fail_miss else 0}\t{1 if k in fail_het else 0}\t"
                f"{1 if k in fail_pihat else 0}\t{1 if k in all_fail else 0}\n"
            )
    tmp_sum.replace(f"{prefix}.sample_qc_summary.tsv")
    print(f"[Stage01 sample_qc] total={n} clean={len(clean_keep)} fail_miss={len(fail_miss)} fail_het={len(fail_het)} fail_pihat={len(fail_pihat)}")


if __name__ == "__main__":
    main()
