"""Stage 07. Score the same panel and trait in each MAGMA process, then verify one genome-wide merge."""
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.models import MAGMA_MIN_N


def expected_genes(annot, pval):
    # Genes with no tested SNP cannot enter the gene-level test.
    with pval.open() as f:
        if next(f, "").split() != ["SNP", "P"]:
            raise ValueError("Expected SNP and P columns")
        markers = set()
        for line in f:
            marker, p = line.split()
            if not 0 <= float(p) <= 1 or marker in markers:
                raise ValueError(f"Invalid or repeated SNP: {marker}")
            markers.add(marker)
    genes = {}
    seen = set()
    with annot.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            gene, region, *snps = line.split()
            chrom = int(region.split(":")[0])
            if gene in seen or not 1 <= chrom <= 12:
                raise ValueError(f"Invalid rice annotation: {gene} {region}")
            seen.add(gene)
            if not markers.isdisjoint(snps):
                genes.setdefault(chrom, set()).add(gene)
    if not genes:
        raise ValueError("No gene with tested markers")
    return genes


def check_result(prefix, expected, n):
    """A zero exit code from --merge alone does not prove that all batches were read."""
    rows = {}
    with Path(f"{prefix}.genes.out").open() as f:
        data = (line.split() for line in f if line.strip() and not line.startswith("#"))
        header = next(data, [])
        gene, chrom, count, p = [header.index(k) for k in ("GENE", "CHR", "N", "P")]
        for fields in data:
            key = fields[gene]
            if (len(fields) != len(header) or key in rows or int(fields[count]) != n
                    or key not in expected.get(int(fields[chrom]), set()) or not 0 <= float(fields[p]) <= 1):
                raise ValueError(f"{prefix}: invalid, duplicate or unexpected gene {key}")
            rows[key] = fields
    if len(rows) != sum(map(len, expected.values())):
        raise ValueError(f"{prefix}: incomplete gene set ({len(rows)} genes)")
    raw = set()
    with Path(f"{prefix}.genes.raw").open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            key, chrom, _ = line.split(maxsplit=2)
            if key in raw or key not in expected.get(int(chrom), set()):
                raise ValueError(f"{prefix}: invalid raw gene {key}")
            raw.add(key)
    if raw != rows.keys():
        raise ValueError(f"{prefix}: raw and summary genes differ")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", choices=("chromosome", "serial"), required=True)
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--bfile", required=True)
    p.add_argument("--gene-annot", type=Path, required=True)
    p.add_argument("--pval", type=Path, required=True)
    p.add_argument("--n", type=int, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    args = p.parse_args()
    if args.workers < 1 or args.n < MAGMA_MIN_N or not args.command:
        p.error(f"Need a MAGMA command, CPUs > 0 and N >= {MAGMA_MIN_N}")
    batches = Path(f"{args.out}.batches")
    for suffix in ("genes.out", "genes.raw", "log"):
        if Path(f"{args.out}.{suffix}").exists():
            raise FileExistsError(f"Output already exists: {args.out}.{suffix}")
    batches.mkdir()
    genes = expected_genes(args.gene_annot, args.pval)
    cpus = min(args.workers, len(genes)) if args.mode == "chromosome" else 1
    print(f"MAGMA mode={args.mode} workers={cpus} N={args.n} chromosomes={sorted(genes)}", flush=True)
    scan = [*args.command, "--bfile", args.bfile, "--gene-annot", args.gene_annot,
            "--pval", args.pval, f"N={args.n}"]
    joint = batches / "joint"
    prefix = batches / "scan"

    def batch(chrom):
        with (batches / f"chr{chrom}.log").open("x") as log:
            subprocess.run([*scan, "--batch", str(chrom), "chr", "--out", prefix],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        rows = check_result(f"{prefix}.batch{chrom}_chr", {chrom: genes[chrom]}, args.n)
        print(f"Chr{chrom} verified {len(rows)} genes", flush=True)
        return rows

    if args.mode == "chromosome" and len(genes) > 1:
        # Independent MAGMA processes share only read-only input and one automatic batch prefix.
        with ThreadPoolExecutor(max_workers=cpus) as pool:
            parts = {k: row for rows in pool.map(batch, sorted(genes)) for k, row in rows.items()}
        subprocess.run([*args.command, "--merge", prefix, "--out", joint], check=True)
        if check_result(joint, genes, args.n) != parts:
            raise ValueError("MAGMA merge changed gene statistics")
    else:
        subprocess.run([*scan, "--out", joint], check=True)
        check_result(joint, genes, args.n)
    # Only verified genome-wide results are visible to the one subsequent BH correction.
    for suffix in ("log", "genes.raw", "genes.out"):
        result = Path(f"{joint}.{suffix}")
        if suffix != "log" or result.exists():
            result.rename(f"{args.out}.{suffix}")
    print(f"Verified {sum(map(len, genes.values()))} genes. Apply BH once across the whole genome.")


if __name__ == "__main__":
    main()
