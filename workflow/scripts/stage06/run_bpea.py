#!/usr/bin/env python3
"""Run BPEA in isolation and validate the interval table before publishing."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile


def normalize(source, output):
    count = 0
    with source.open(encoding="utf-8-sig", newline="") as fh, output.open("w", newline="", encoding="utf-8") as out:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, [])
        lower = [h.strip().lower() for h in header]
        columns = []
        for aliases in (("chr", "chrom", "chromosome"), ("start", "qtl_start", "start_bp"),
                        ("end", "qtl_end", "end_bp")):
            matches = [i for i, name in enumerate(lower) if name in aliases]
            if len(matches) != 1:
                raise ValueError(f"missing or ambiguous BPEA {aliases[0]}: {header}")
            columns.append(matches[0])
            header[matches[0]] = aliases[0].upper()
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        c, s, e = columns
        for row in reader:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"invalid BPEA row {reader.line_num}")
            chrom = row[c].strip().lower()
            chrom = int(chrom[3:] if chrom.startswith("chr") else chrom)
            start, end = int(row[s]), int(row[e])
            if not (1 <= chrom <= 12 and 1 <= start <= end):
                raise ValueError(f"invalid BPEA interval {row}")
            row[c], row[s], row[e] = chrom, start, end
            writer.writerow(row)
            count += 1
    return count


def main():
    p = argparse.ArgumentParser()
    for name in ("bin", "bfile", "gwas", "gff", "threads"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--p1", type=float, required=True)
    p.add_argument("--intervals", type=Path, required=True)
    p.add_argument("--audit", type=Path, required=True)
    args = p.parse_args()
    if not 0 < args.p1 <= 1:
        p.error("invalid BPEA p1")
    outdir = args.intervals.parent
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        subprocess.run([args.bin, "qtl", "--bfile", args.bfile, "--gwas", args.gwas,
                        "--p1", str(args.p1), "--gff", args.gff, "-p", str(Path(tmp) / "bpea"),
                        "-t", args.threads], check=True)
        tables = list(Path(tmp).glob("*intervals*.tsv"))
        if len(tables) != 1:
            raise ValueError(f"expected one BPEA interval table, found {tables}")
        normalized = Path(tmp) / "normalized.tsv"
        n = normalize(tables[0], normalized)
        normalized.replace(args.intervals)
    audit = {"model": "bpea", "n_intervals": n, "status": "OK" if n else "NO_INTERVALS"}
    args.audit.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
