"""Recode the shared chromosome BEDs in parallel. The whole panel still defines the kinship."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--parts", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    args = parser.parse_args()
    chromosomes = sorted(int(p.stem[3:]) for p in args.panel.glob("chr*.bed"))
    if not chromosomes or args.workers < 1 or not args.command:
        parser.error("Supply the per-chromosome panel, positive CPU count and PLINK command")
    args.parts.mkdir()

    def recode(chrom):
        stem = f"chr{chrom}"
        cmd = [*args.command, "--bfile", args.panel/stem, "--recode", "12", "transpose",
               "--output-missing-genotype", "0", "--keep-allele-order", "--allow-extra-chr",
               "--threads", "1", "--memory", "1536", "--out", args.parts/stem]
        with (args.parts/f"{stem}.console.log").open("x") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        return (args.parts/f"{stem}.tfam").read_bytes()

    with ThreadPoolExecutor(max_workers=min(len(chromosomes), args.workers)) as pool:
        samples = list(pool.map(recode, chromosomes))
    if not samples[0] or any(s != samples[0] for s in samples):
        raise ValueError("PLINK sample order differs across EMMAX partitions")
    with args.out.with_suffix(".tfam").open("xb") as out:
        out.write(samples[0])
    with args.out.with_suffix(".tped").open("xb") as out:
        for chrom in chromosomes:
            with (args.parts/f"chr{chrom}.tped").open("rb") as source:
                shutil.copyfileobj(source, out, length=8 << 20)
    print(f"Prepared {len(chromosomes)} chromosome panels and one whole-panel TPED")


if __name__ == "__main__":
    main()
