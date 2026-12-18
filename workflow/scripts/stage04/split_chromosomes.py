"""Share intact SNP-major PLINK records by chromosome across GEMMA and EMMAX traits."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from pathlib import Path


def split_panel(panel, dest, workers=1):
    fam = Path(f"{panel}.fam").read_bytes()
    n = len(fam.splitlines())
    width = (n + 3) // 4
    bed = Path(f"{panel}.bed")
    with bed.open("rb") as source:
        header = source.read(3)
    if header != b"\x6c\x1b\x01" or n < 1 or workers < 1:
        raise ValueError("Expected SNP-major BED, a nonempty FAM and at least one worker")
    dest.mkdir()
    regions = {}
    offset = len(header)
    with Path(f"{panel}.bim").open("rb") as bim:
        for label, lines in groupby(bim, lambda line: line.split(None, 1)[0]):
            chrom = int(label.decode().lower().removeprefix("chr"))
            if not 1 <= chrom <= 12 or chrom <= max(regions, default=0):
                raise ValueError("Expected contiguous rice chromosomes in numeric BIM order")
            count = 0
            with (dest/f"chr{chrom}.bim").open("xb") as out:
                for line in lines:
                    out.write(line)
                    count += 1
            regions[chrom] = offset, count * width
            offset += count * width
    if not regions or offset != bed.stat().st_size:
        raise ValueError("PLINK BED size does not match BIM/FAM")

    def copy_chromosome(chrom):
        start, remaining = regions[chrom]
        (dest/f"chr{chrom}.fam").write_bytes(fam)
        with bed.open("rb") as source, (dest/f"chr{chrom}.bed").open("xb") as out:
            source.seek(start)
            out.write(header)
            while remaining:
                chunk = source.read(min(8 << 20, remaining))
                if not chunk:
                    raise ValueError(f"Truncated BED on chromosome {chrom}")
                out.write(chunk)
                remaining -= len(chunk)
        print(f"Chr{chrom} {regions[chrom][1] // width} markers, {n} individuals")

    with ThreadPoolExecutor(max_workers=min(workers, len(regions))) as pool:
        list(pool.map(copy_chromosome, regions))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bfile", required=True)
    parser.add_argument("--dest", required=True, type=Path)
    parser.add_argument("--workers", required=True, type=int)
    args = parser.parse_args()
    split_panel(args.bfile, args.dest, args.workers)
