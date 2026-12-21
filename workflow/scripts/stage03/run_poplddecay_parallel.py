#!/usr/bin/env python3
"""Stage 03: Multi-core chromosome-parallel PopLDdecay wrapper."""
from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import math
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
    p.add_argument("--container", choices=("singularity","apptainer"), default="singularity")
    p.add_argument("--tmpdir", required=True)
    return p.parse_args()


def run_one_chrom(spec):
    chrom, vcf, max_dist, subpop, sif, bind, work_dir, container = spec
    chr_vcf = Path(work_dir) / f"{chrom}.vcf.gz"
    out_pre = Path(work_dir) / f"ld.{chrom}"
    subprocess.run(
        [container, "exec", "-B", bind, sif, "bcftools", "view", "-r", chrom, "-Oz", "-o", str(chr_vcf), vcf],
        check=True, stdout=subprocess.DEVNULL,
    )
    cmd = [container, "exec", "-B", bind, sif, "PopLDdecay", "-InVCF", str(chr_vcf), "-MaxDist", str(max_dist), "-OutStat", str(out_pre)]
    if subpop:
        cmd.extend(["-SubPop", subpop])
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    chr_vcf.unlink(missing_ok=True)
    return Path(f"{out_pre}.stat.gz")


HEADER = "#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs"


def read_stat(path, max_kb):
    """PopLDdecay prints means and sums to four decimal places."""
    previous = 0
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        if stream.readline().split() != HEADER.split():
            raise ValueError(f"Invalid PopLDdecay header: {path}")
        for line_no, line in enumerate(stream, 2):
            fields = line.split()
            try:
                distance, mean, d_mean, total, d_total, count = fields
                distance, count = int(distance), int(count)
                if not previous < distance <= max_kb * 1000 or count <= 0:
                    raise ValueError("Invalid distance or pair count")
                pairs = [(mean, total)]
                if (d_mean, d_total) != ("NA", "NA"):
                    pairs.append((d_mean, d_total))
                for avg, summed in pairs:
                    avg, summed = float(avg), float(summed)
                    if not (0 <= avg <= 1 and 0 <= summed <= count and
                            math.isclose(avg, summed / count, abs_tol=.00010001)):
                        raise ValueError("Inconsistent LD mean, sum or count")
            except ValueError as exc:
                raise ValueError(f"Invalid LD data in {path} line {line_no}: {line.strip()}") from exc
            previous = distance
            yield distance, float(total), count
    if not previous:
        raise ValueError(f"No LD pairs in {path}")


def main():
    args = parse_args()
    if args.threads < 1 or args.max_dist < 1 or len(set(args.chroms)) != len(args.chroms):
        raise ValueError("Expected unique chromosomes, positive threads and distance")
    if Path(args.out_stat_gz).exists():
        raise FileExistsError(args.out_stat_gz)
    Path(args.tmpdir).mkdir(parents=True, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="popld_", dir=args.tmpdir)
    try:
        specs = [(c, args.vcf, args.max_dist, args.subpop, args.sif, args.bind, work_dir, args.container) for c in args.chroms]
        workers = min(args.threads, len(specs))
        print(f"[PopLDdecay] {len(specs)} chromosomes, {workers} workers", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            stat_files = list(pool.map(run_one_chrom, specs))
        sum_r2 = defaultdict(float)
        num_pairs = defaultdict(int)
        for chrom, sf in zip(args.chroms, stat_files):
            for distance, total, count in read_stat(sf, args.max_dist):
                sum_r2[distance] += total
                num_pairs[distance] += count
            print(f"[PopLDdecay] {chrom} validated", flush=True)
        out_path = Path(args.out_stat_gz)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_out = Path(str(out_path) + ".tmp.gz")
        with gzip.open(tmp_out, "wt", encoding="utf-8") as out:
            out.write(HEADER + "\n")
            for d in sorted(num_pairs):
                cnt = num_pairs[d]
                if cnt > 0:
                    out.write(f"{d}\t{sum_r2[d]/cnt:.4f}\tNA\t{sum_r2[d]:.4f}\tNA\t{cnt}\n")
        tmp_out.replace(out_path)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
