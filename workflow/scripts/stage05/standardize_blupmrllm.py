#!/usr/bin/env python3
"""Stage 05: Finalize BLUPmrMLM outputs from a single execution directory."""
import argparse
import csv
from pathlib import Path

from stage05_io import one_file, write_lod_results


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--search-root", required=True, type=Path)
    p.add_argument("--bim", required=True)
    p.add_argument("--min-lod", required=True, type=float)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-manht", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()
    files = list(args.search_root.rglob("*.csv"))
    inter = one_file((p for p in files if "intermediate" in p.name.lower()), "BLUP intermediate CSV")
    final = one_file((p for p in files if "final" in p.name.lower() and "result" in p.name.lower()),
                     "BLUP final result CSV")
    with final.open(newline="", encoding="utf-8-sig") as f:
        write_lod_results(args, "blupmrllm", csv.reader(f), inter, {"final_csv": str(final)})


if __name__ == "__main__":
    main()
