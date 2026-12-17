#!/usr/bin/env python3
"""Stage 05: Finalize BLUPmrMLM outputs from a single execution directory."""
import argparse
import csv
from collections import Counter
from pathlib import Path

from stage05_io import check_panel, coordinate, number, one_file, write_lod_results


def marker_audit(path, bim):
    """Keep invalid tests visible, but never pass them into a final hit table."""
    statuses = {}
    fits = set()
    coords = {}
    with path.open(newline="", encoding="utf-8-sig") as stream:
        source = csv.DictReader(stream)
        if not {"SNP", "CHR", "BP", "P", "Status", "Variance_Fit"} <= set(source.fieldnames or []):
            raise ValueError("BLUP scan requires SNP, CHR, BP, P, Status and Variance_Fit")
        for row in source:
            fits.add(row["Variance_Fit"])
            marker, status = row["SNP"], row["Status"]
            if marker in statuses or status not in {"OK", "MONOMORPHIC", "INVALID_VARIANCE", "INVALID_EFFECT"}:
                raise ValueError(f"Unexpected BLUP marker or status: {marker}, {status}")
            p = number(row["P"], optional=True)
            if (status == "OK") != (p is not None) or (p is not None and not 0 <= p <= 1):
                raise ValueError(f"BLUP P and status disagree for {marker}")
            statuses[marker] = status
            coords[marker] = coordinate(row["CHR"], row["BP"])
    count, _ = check_panel(bim, coords)
    if len(statuses) != count or "OK" not in statuses.values():
        raise ValueError("Incomplete or entirely invalid BLUP scan")
    if len(fits) != 1 or not fits <= {"CONVERGED", "NOT_CONVERGED", "UNVERIFIED"}:
        raise ValueError("Missing or inconsistent BLUP variance fit")
    return statuses, fits.pop()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--search-root", required=True, type=Path)
    p.add_argument("--bim", required=True)
    p.add_argument("--min-lod", required=True, type=float)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-manht", required=True)
    p.add_argument("--out-audit", required=True)
    p.add_argument("--original-mrmlm", action="store_true",
                   help="Standalone import of native mrMLM tables without per-marker status")
    args = p.parse_args()
    files = list(args.search_root.rglob("*.csv"))
    inter = one_file((p for p in files if "intermediate" in p.name.lower()), "BLUP intermediate CSV")
    final = one_file((p for p in files if "final" in p.name.lower() and "result" in p.name.lower()),
                     "BLUP final result CSV")
    audit = {"final_csv": str(final)}
    eligible = True
    if args.original_mrmlm:
        audit["input_format"] = "NATIVE_MRMLM_NO_STATUS"
    else:
        statuses, fit = marker_audit(inter, args.bim)
        eligible = fit == "CONVERGED"
        audit["variance_fit"] = fit
        audit["marker_status"] = dict(Counter(statuses.values()))
        with final.open(newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                if statuses.get(row["SNP"]) != "OK":
                    raise ValueError(f"Non-estimable BLUP marker in final results: {row['SNP']}")
    with final.open(newline="", encoding="utf-8-sig") as f:
        write_lod_results(args, "blupmrllm", csv.reader(f), inter, audit, eligible=eligible)


if __name__ == "__main__":
    main()
