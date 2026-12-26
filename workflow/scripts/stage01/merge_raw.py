"""按 chrom.mapid 顺序拼接 SNP-major PLINK 分片，核对样本、染色体和记录数。"""
import shutil
import sys
from pathlib import Path


def merge(folder, prefix, mapping, audit):
    fam = (folder / (mapping[0][0] + ".fam")).read_bytes()
    samples = len(fam.splitlines())
    if not samples:
        raise ValueError("FAM 没有样本")
    totals = [0, 0, 0]
    with open(prefix+".bed", "xb") as bed, open(prefix+".bim", "xb") as bim:
        # PLINK 1 SNP-major 格式每个位点占 ceil(N/4) 字节，文件头只能保留一次。
        bed.write(b"\x6c\x1b\x01")
        for chrom, number in mapping:
            # A dot in a chromosome accession is part of its name, e.g. NC_029256.1.
            if (folder / f"{chrom}.fam").read_bytes() != fam:
                raise ValueError(f"{chrom} 样本或顺序不一致")
            counts = list(map(int, (folder / f"{chrom}.counts").read_text().split()))
            if len(counts) != 3:
                raise ValueError(f"{chrom} 过滤计数缺失")
            totals = [a+b for a, b in zip(totals, counts)]
            sites = counts[0]+counts[1]
            with (folder / f"{chrom}.bim").open("rb") as data:
                n = 0
                for line in data:
                    if line.split(None, 1)[0] != number.encode():
                        raise ValueError(f"{chrom} BIM 染色体异常")
                    bim.write(line)
                    n += 1
            piece = folder / f"{chrom}.bed"
            with piece.open("rb") as data:
                if n != sites or data.read(3) != b"\x6c\x1b\x01" or piece.stat().st_size != 3 + sites*((samples+3)//4):
                    raise ValueError(f"{chrom} BED 格式、长度或 SNP 数不符")
                shutil.copyfileobj(data, bed, 1024*1024)
    with open(prefix+".fam", "xb") as out:
        out.write(fam)
    with open(audit, "x") as out:
        print("PASS\tUnfiltered\tRejected", file=out)
        print(*totals, sep="\t", file=out)
    print("RAW_EXTRACT_OK", "snps=", sum(totals[:2]), "samples=", samples)


if __name__ == "__main__":
    folder, prefix, map_file, audit = sys.argv[1:]
    mapping = [row.split() for row in Path(map_file).read_text().splitlines() if row.strip()]
    merge(Path(folder), prefix, mapping, audit)
