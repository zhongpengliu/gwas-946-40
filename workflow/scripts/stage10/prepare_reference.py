#!/usr/bin/env python3
"""Write SnpEff-only copies of FASTA/GFF3 using the literal clean-VCF chromosome names."""
import argparse
from pathlib import Path
import sys

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import (indexed_chromosomes, parse_rice_chrom, read_chrom_map,
                                  read_fasta_sizes, require_nuclear_chromosomes)


def copy_fasta(source, target, cmap, native):
    sizes, seen = {}, set()
    name = None
    with source.open("rb") as inp, target.open("xb") as out:
        for line in inp:
            if line.startswith(b">"):
                fields = line[1:].split(None, 1)
                if not fields or line[1:2].isspace():
                    raise ValueError("Missing or malformed FASTA identifier")
                token = fields[0]
                raw = token.decode()
                number = parse_rice_chrom(raw, cmap)
                name = native[number] if number else raw
                if name in sizes:
                    raise ValueError(f"Duplicate FASTA chromosome after mapping: {name}")
                if number:
                    seen.add(number)
                sizes[name] = 0
                line = b">" + name.encode() + line[len(token)+1:]
            elif name is None:
                raise ValueError("Expected FASTA header")
            else:
                sizes[name] += len(line.strip())
            out.write(line)
    require_nuclear_chromosomes(seen)
    if any(size == 0 for size in sizes.values()):
        raise ValueError("Empty FASTA record")
    return sizes


def mapped_gff(source, cmap, native, sizes):
    """Stage 00 checks the same records that Stage 10 will send to SnpEff."""
    names, genes = {}, set()

    def sequence(raw, start, stop):
        c = parse_rice_chrom(raw, cmap)
        name = native[c] if c else raw
        if names.setdefault(name, raw) != raw:
            raise ValueError(f"Ambiguous GFF3 contigs for {name}")
        if name not in sizes or not 1 <= int(start) <= int(stop) <= sizes[name]:
            raise ValueError(f"GFF3 entry outside FASTA: {raw} {start}-{stop}")
        return name, c

    with source.open() as inp:
        for n, line in enumerate(inp, 1):
            if line.startswith("##FASTA"):
                break  # The separately declared FASTA is the sequence source.
            if line.startswith(("##sequence-region ", "##sequence-region\t")):
                flag, raw, start, stop = line.split()
                name, _ = sequence(raw, start, stop)
                line = f"{flag} {name} {start} {stop}\n"
            elif line.strip() and not line.startswith("#"):
                fields = line.split("\t", 8)
                if len(fields) != 9:
                    raise ValueError(f"Malformed GFF3 record at line {n}")
                fields[0], c = sequence(fields[0], fields[3], fields[4])
                if c and fields[2] == "gene":
                    genes.add(c)
                line = "\t".join(fields)
            yield line
    missing = sorted(set(native) - genes)
    if missing:
        raise ValueError(f"No GFF3 genes on chromosomes {missing}. Check chrom_map and the annotation.")


def validate_reference(fasta, gff, cmap, native):
    """Reject missing or incompatible annotations without writing any copies."""
    require_nuclear_chromosomes(native)
    sizes = read_fasta_sizes(fasta, verify=True)
    names = indexed_chromosomes(sizes, cmap)
    require_nuclear_chromosomes(names)
    lengths = {c: sizes.pop(raw) for c, raw in names.items()}
    sizes.update({native[c]: size for c, size in lengths.items()})
    for _ in mapped_gff(gff, cmap, native, sizes):
        pass
    return lengths


def prepare(fasta, gff, cmap, native, target):
    require_nuclear_chromosomes(native)
    target.mkdir(parents=True, exist_ok=False)
    sizes = copy_fasta(fasta, target/"sequences.fa", cmap, native)
    with (target/"genes.gff").open("x") as out:
        out.writelines(mapped_gff(gff, cmap, native, sizes))
    for c, name in sorted(native.items()):
        print(f"Chr{c}\t{name}\t{sizes[name]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    inputs = config["input"]
    chrom_map = read_chrom_map(inputs["chrom_map"])
    contigs = {int(c): n for c, n in config["panel_contigs"]["clean"].items()}
    prepare(Path(inputs["ref_fasta"]), Path(inputs["ref_gff3"]), chrom_map, contigs, args.out_dir)
