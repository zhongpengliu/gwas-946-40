"""One GEMMA -lmm 1 scan per chromosome with the original, genome-wide K, PCs and trait."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

if __package__:
    from .standardize_gwas import gemma_counts, gemma_inputs, gemma_null
else:
    from standardize_gwas import gemma_counts, gemma_inputs, gemma_null


def join_results(directory, chromosomes, trait, dest, *, require_null=False):
    """Retain individual logs, reconcile all analyzed counts, and concatenate in BIM order."""
    header = None
    shared_null = None
    total = tested = 0
    temp = Path(f"{dest}.assoc.tmp")
    with temp.open("xb") as out:
        for c in chromosomes:
            path = directory/f"chr{c}.log.txt"
            markers, active, measured = gemma_counts(path, trait, chromosome=True)
            if require_null and active:
                current = gemma_inputs(path), gemma_null(path)
                if shared_null is not None and current != shared_null:
                    raise ValueError(f"GEMMA null model differs on chromosome {c}")
                shared_null = current
            total += markers
            tested += active
            with (directory/f"chr{c}.assoc.txt").open("rb") as part:
                first = part.readline()
                if header is None:
                    header = first
                    if header.split()[:2] != [b"chr", b"rs"]:
                        raise ValueError("Unexpected GEMMA header")
                    out.write(header)
                if first != header:
                    raise ValueError(f"Inconsistent GEMMA header on chromosome {c}")
                count = 0
                for row in part:
                    if int(row.split(None, 1)[0].lower().removeprefix(b"chr")) != c:
                        raise ValueError(f"Marker from wrong chromosome in chr{c}")
                    out.write(row)
                    count += 1
                if count != active:
                    raise ValueError(f"Chr{c} association count disagrees with GEMMA log")
    if not tested:
        raise ValueError("GEMMA reported an empty genome-wide analysis")
    with Path(f"{dest}.log.txt").open("x") as log:
        print(f"## Combined GEMMA counts. Per-chromosome logs under {directory}", file=log)
        print(f"## number of total individuals = {len(trait.read_text().splitlines())}", file=log)
        print(f"## number of analyzed individuals = {measured}", file=log)
        print(f"## number of total SNPs/var = {total}", file=log)
        print(f"## number of analyzed SNPs/var = {tested}", file=log)
        if shared_null is not None:
            (pheno, kin, cov), variances = shared_null
            print(f"## GEMMA null model inputs = -p {pheno} -k {kin} -c {cov}", file=log)
            for name, value in zip(("vg", "ve"), variances):
                print(f"## {name} estimate in the null model = {value}", file=log)
    temp.rename(f"{dest}.assoc.txt")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--parts", type=Path)
    source.add_argument("--bfile", type=Path)
    parser.add_argument("-p", required=True)
    parser.add_argument("--trait-file", type=Path, required=True)
    parser.add_argument("-k", required=True)
    parser.add_argument("-c", required=True)
    parser.add_argument("-miss", required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--require-null", action="store_true", help="Check null variances for matched fine mapping")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    args = parser.parse_args()
    if args.workers < 1 or not args.command:
        parser.error("Specify a positive CPU count and a GEMMA command")
    dest = args.out
    if any(Path(f"{dest}.{suffix}").exists() for suffix in ("assoc.txt", "log.txt")):
        raise FileExistsError(f"Output already exists: {dest}")

    def scan(panel, prefix):
        cmd = [*args.command, "-bfile", panel, "-p", args.p, "-k", args.k, "-c", args.c,
               "-lmm", "1", "-miss", args.miss, "-maf", "0.01", "-hwe", "0",
               "-outdir", prefix.parent, "-o", prefix.name]
        with Path(f"{prefix}.console.log").open("x") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f"Completed {prefix.name}", flush=True)

    if args.bfile:
        scan(args.bfile, dest)
        if args.require_null:
            gemma_null(f"{dest}.log.txt")
        return

    directory = Path(f"{dest}.chromosomes")
    directory.mkdir()
    chromosomes = sorted(int(f.stem[3:]) for f in args.parts.glob("chr*.bed"))
    if not chromosomes or not all(1 <= c <= 12 for c in chromosomes):
        raise ValueError("Missing or invalid chromosome partitions")
    workers = min(args.workers, len(chromosomes))
    print(f"GEMMA workers={workers} chromosomes={chromosomes}", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda c: scan(args.parts/f"chr{c}", directory/f"chr{c}"), chromosomes))
    join_results(directory, chromosomes, args.trait_file, dest, require_null=args.require_null)


if __name__ == "__main__":
    main()
