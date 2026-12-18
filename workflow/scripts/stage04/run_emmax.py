"""Run one EMMAX model and trait with common K, covariates and sample order across chromosomes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def join_results(directory, chromosomes, bim, dest):
    """EMMAX gives no coordinates. Reconcile the ordered SNP IDs and the null fit before joining."""
    null_fit = (directory/f"chr{chromosomes[0]}.reml").read_bytes()
    if not null_fit.strip():
        raise ValueError("Empty EMMAX variance fit")
    tmp = Path(f"{dest}.ps.tmp")
    with bim.open("rb") as markers, tmp.open("xb") as combined:
        for chrom in chromosomes:
            if (directory/f"chr{chrom}.reml").read_bytes() != null_fit:
                raise ValueError(f"EMMAX null fit differs on chromosome {chrom}")
            count = 0
            with (directory/f"chr{chrom}.ps").open("rb") as stats:
                for row in stats:
                    fields = markers.readline().split()
                    if (len(fields) != 6 or int(fields[0].lower().removeprefix(b"chr")) != chrom
                            or row.split(None, 1)[:1] != [fields[1]]):
                        raise ValueError(f"EMMAX marker differs from BIM on chromosome {chrom}")
                    combined.write(row)
                    count += 1
            if not count:
                raise ValueError(f"Empty EMMAX scan for chromosome {chrom}")
            print(f"Chr{chrom} verified {count} markers")
        if markers.readline():
            raise ValueError("EMMAX omitted one or more markers")
    with Path(f"{dest}.reml").open("xb") as out:
        out.write(null_fit)
    tmp.rename(f"{dest}.ps")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts", type=Path, required=True)
    parser.add_argument("--bim", type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    args = parser.parse_args()
    chromosomes = sorted(int(p.stem[3:]) for p in args.parts.glob("chr*.tped"))
    if not chromosomes or args.workers < 1 or not args.command:
        parser.error("Supply the per-chromosome TPEDs, positive CPU count and EMMAX command")
    for suffix in ("ps", "reml", "ps.tmp"):
        path = Path(f"{args.out}.{suffix}")
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Output already exists: {path}")
    directory = Path(f"{args.out}.chromosomes")
    directory.mkdir()

    def scan(chrom):
        stem = f"chr{chrom}"
        cmd = [*args.command, "-t", args.parts/stem, "-o", directory/stem]
        with (directory/f"{stem}.console.log").open("x") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        print(f"Completed {stem}", flush=True)

    with ThreadPoolExecutor(max_workers=min(len(chromosomes), args.workers)) as pool:
        list(pool.map(scan, chromosomes))
    join_results(directory, chromosomes, args.bim, args.out)


if __name__ == "__main__":
    main()
