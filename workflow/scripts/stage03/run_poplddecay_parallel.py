#!/usr/bin/env python3
"""Stage 03: Multi-core chromosome-parallel PopLDdecay wrapper."""
from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", required=True)
    p.add_argument("--out-stat-gz", required=True)
    p.add_argument("--max-dist", type=int, default=500)
    p.add_argument("--subpop", default="")
    p.add_argument("--chroms", nargs="+", default=[f"Chr{i}" for i in range(1, 13)])
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--tmpdir", required=True)
    return p.parse_args()


def run_one_chrom(spec):
    chrom, vcf, max_dist, subpop, sif, bind, work_dir = spec
    chr_vcf = Path(work_dir) / f"{chrom}.vcf.gz"
    out_pre = Path(work_dir) / f"ld.{chrom}"
    subprocess.run(
        ["singularity", "exec", "-B", bind, sif, "bcftools", "view", "-r", chrom, "-Oz", "-o", str(chr_vcf), vcf],
        check=True, stdout=subprocess.DEVNULL,
    )
    cmd = ["singularity", "exec", "-B", bind, sif, "PopLDdecay", "-InVCF", str(chr_vcf), "-MaxDist", str(max_dist), "-OutStat", str(out_pre)]
    if subpop:
        cmd.extend(["-SubPop", subpop])
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"[PopLDdecay] {chrom} finished", flush=True)
    chr_vcf.unlink(missing_ok=True)
    return Path(f"{out_pre}.stat.gz")


def main():
    args = parse_args()
    Path(args.tmpdir).mkdir(parents=True, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="popld_", dir=args.tmpdir)
    try:
        specs = [(c, args.vcf, args.max_dist, args.subpop, args.sif, args.bind, work_dir) for c in args.chroms]
        workers = min(args.threads, len(specs))
        print(f"[PopLDdecay] {len(specs)} chromosomes, {workers} workers", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            stat_files = list(pool.map(run_one_chrom, specs))
        sum_r2 = defaultdict(float)
        num_pairs = defaultdict(int)
        for sf in stat_files:
            with gzip.open(sf, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) < 6:
                        continue
                    d = int(parts[0])
                    sum_r2[d] += float(parts[3])
                    num_pairs[d] += int(parts[5])
        out_path = Path(args.out_stat_gz)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_out = Path(str(out_path) + ".tmp.gz")
        with gzip.open(tmp_out, "wt", encoding="utf-8") as out:
            out.write("#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n")
            for d in sorted(num_pairs):
                cnt = num_pairs[d]
                if cnt > 0:
                    out.write(f"{d}\t{sum_r2[d]/cnt:.4f}\tNA\t{sum_r2[d]:.4f}\tNA\t{cnt}\n")
        tmp_out.replace(out_path)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
