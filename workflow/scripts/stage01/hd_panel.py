"""Build a genotype-only PLINK subset. Validate FAM, map, alleles and packed genotypes."""

import argparse
import json
import subprocess
from pathlib import Path


def component(stem, ext):
    return Path(str(stem) + "." + ext)


def check_subset(full, hd, qc):
    def samples(stem):
        with component(stem, "fam").open() as f:
            return [line.split()[:2] for line in f]

    ids = samples(full)
    if len(ids) != qc["n_samples"] or samples(hd) != ids:
        raise ValueError("HD sample order differs from full FAM")
    # PLINK SNP-major BED has a three-byte header and four dosages per byte.
    width = (len(ids) + 3) // 4
    with (
        component(full, "bim").open() as source,
        component(hd, "bim").open() as subset,
        component(full, "bed").open("rb") as bed,
        component(hd, "bed").open("rb") as small,
    ):
        if bed.read(3) != b"\x6c\x1b\x01" or small.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected SNP-major BED")
        row = next(subset, "").split()
        seen = set()
        total = 0
        for total, line in enumerate(source, 1):
            marker = line.split()
            packed = bed.read(width)
            if len(packed) != width:
                raise ValueError("Truncated source BED")
            if not row or marker[1] != row[1]:
                continue
            if len(row) != 6 or row != marker or row[1] in seen:
                raise ValueError("Invalid HD BIM marker or allele order")
            if small.read(width) != packed:
                raise ValueError("HD BED genotype mismatch at " + row[1])
            seen.add(row[1])
            row = next(subset, "").split()
        if row or not seen or total != qc["n_snps_M"] or small.read(1) or bed.read(1):
            raise ValueError("HD panel does not match the full genotype panel")
    return len(seen)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plink", required=True)
    p.add_argument("--source", required=True)
    p.add_argument("--metrics", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--window", type=int, required=True)
    p.add_argument("--step", type=int, required=True)
    p.add_argument("--r2", type=float, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--threads", type=int, required=True)
    args = p.parse_args()
    dest = args.output
    qc = json.loads(args.metrics.read_text())
    metrics = dest.parent / "qc_metrics.json"
    if metrics.exists() or any(dest.parent.glob(dest.name + ".*")):
        raise FileExistsError("HD outputs already exist. Start a new batch.")
    dest.parent.mkdir(parents=True, exist_ok=True)
    plink = [
        args.plink,
        "--bfile",
        args.source,
        "--keep-allele-order",
        "--allow-extra-chr",
        "--seed",
        str(args.seed),
        "--threads",
        str(args.threads),
    ]
    # Preserve the pruning log separately from the bed extraction log.
    prune = str(dest) + ".ld"
    subprocess.run(
        plink + ["--indep-pairwise", str(args.window), str(args.step), str(args.r2), "--out", prune],
        check=True,
    )
    subprocess.run(plink + ["--extract", prune + ".prune.in", "--make-bed", "--out", str(dest)], check=True)
    n = check_subset(args.source, dest, qc)
    with open(prune + ".prune.in") as f:
        if sum(1 for line in f if line.strip()) != n:
            raise ValueError("Unexpected marker count after PLINK extraction")
    qc.update(
        panel_hd_snps=n,
        panel_hd_ld_window=args.window,
        panel_hd_ld_step=args.step,
        panel_hd_ld_r2=args.r2,
        panel_hd_seed=args.seed,
    )
    with metrics.open("x") as f:
        json.dump(qc, f, indent=2, allow_nan=False)
    print(f"HD panel: {n} markers. See {metrics}")


if __name__ == "__main__":
    main()
