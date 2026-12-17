"""从 bcftools 标准输入生成原始 VCF（stdout）和数字染色体 VCF（节点临时文件）。"""
import re
import sys


def convert(source, keep, numeric, chrom, mapping):
    number = mapping[chrom]
    passed = unfiltered = rejected = 0
    previous = -1
    seen = 0
    for line in source:
        if line.startswith(b"#"):
            keep.write(line)
            if line.startswith(b"##contig=<ID="):
                line = re.sub(rb"^(##contig=<ID=)([^,>]+)",
                              lambda m: m[1] + mapping.get(m[2], m[2]), line)
            numeric.write(line)
            continue

        # 只拆前 7 列。INFO、FORMAT 和所有样本原样复制。
        seq, pos, _, ref, alt, qual, flag, tail = line.split(b"\t", 7)
        if seq != chrom or int(pos) < previous:
            raise ValueError(f"染色体或位点顺序异常: {seq!r} {pos!r}")
        # 索引 VCF 按坐标排序。过滤前编号，保留被拒记录占用的序号。
        seen = seen + 1 if int(pos) == previous else 1
        previous = int(pos)
        if flag == b"PASS":
            passed += 1
        elif flag == b".":
            unfiltered += 1
        else:
            rejected += 1
            continue
        ident = seq + b"__" + pos
        if seen > 1:
            ident += b"_" + str(seen).encode()
        fields = b"\t".join((b"", pos, ident, ref, alt, qual, flag, tail))
        keep.write(seq)
        keep.write(fields)
        numeric.write(number)
        numeric.write(fields)
    if passed + unfiltered == 0:
        raise ValueError(f"{chrom!r} 没有可用 SNP，停止合并")
    return passed, unfiltered, rejected


if __name__ == "__main__":
    chrom, map_file, vcf, counts = sys.argv[1:]
    with open(map_file, "rb") as handle:
        mapping = dict(row.split() for row in handle if row.strip())
    with open(vcf, "wb", buffering=1024*1024) as numeric:
        totals = convert(sys.stdin.buffer, sys.stdout.buffer, numeric, chrom.encode(), mapping)
    with open(counts, "x") as out:
        print(*totals, sep="\t", file=out)
