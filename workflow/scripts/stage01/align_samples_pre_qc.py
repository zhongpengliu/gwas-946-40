#!/usr/bin/env python3
"""Stage 01: Read-only pre-QC intersection of keep_samples_list and non-missing phenotype samples."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--keep-samples", required=True)
    p.add_argument("--traits-table", required=True)
    p.add_argument("--out-samples", required=True)
    p.add_argument("--out-completeness", required=True)
    p.add_argument("--out-audit", required=True)
    return p.parse_args()


def is_valid_num(val: str) -> bool:
    s = str(val or "").strip()
    if not s or s.upper() in ("NA", "NAN", "NULL", "."):
        return False
    try:
        float(s)
        return True
    except ValueError:
        return False


def main():
    args = parse_args()
    keep_raw = []
    seen = set()
    with open(args.keep_samples, encoding="utf-8") as fh:
        for line in fh:
            sid = line.strip().split()[0] if line.strip() else ""
            if sid and sid not in seen:
                seen.add(sid)
                keep_raw.append(sid)

    pheno_counts = {}
    total_cols = 0
    with open(args.traits_table, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"Empty traits table: {args.traits_table}")
        id_col = reader.fieldnames[0]
        val_cols = reader.fieldnames[1:]
        total_cols = len(val_cols)
        for row in reader:
            sid = str(row.get(id_col, "")).strip()
            if not sid:
                continue
            cnt = sum(1 for c in val_cols if is_valid_num(row.get(c, "")))
            pheno_counts[sid] = cnt

    aligned = []
    audit_rows = []
    for sid in keep_raw:
        if sid not in pheno_counts:
            audit_rows.append((sid, 0, total_cols, "DROP_NO_PHENO_RECORD"))
        elif pheno_counts[sid] == 0:
            audit_rows.append((sid, 0, total_cols, "DROP_ALL_PHENO_NA"))
        else:
            aligned.append(sid)
            audit_rows.append((sid, pheno_counts[sid], total_cols, "KEEP"))

    extra_pheno = sorted(set(pheno_counts.keys()) - seen)
    for sid in extra_pheno:
        audit_rows.append((sid, pheno_counts[sid], total_cols, "DROP_NOT_IN_KEEP_LIST"))

    for path in (args.out_samples, args.out_completeness, args.out_audit):
        Path(path).parent.mkdir(parents=True, exist_ok=True)

    tmp_s = Path(args.out_samples + ".tmp")
    tmp_s.write_text("\n".join(aligned) + ("\n" if aligned else ""), encoding="utf-8")
    tmp_s.replace(args.out_samples)

    tmp_c = Path(args.out_completeness + ".tmp")
    with tmp_c.open("w", encoding="utf-8") as fh:
        fh.write("Sample\tn_non_missing_envs\tn_total_cols\n")
        for sid in aligned:
            fh.write(f"{sid}\t{pheno_counts[sid]}\t{total_cols}\n")
    tmp_c.replace(args.out_completeness)

    tmp_a = Path(args.out_audit + ".tmp")
    with tmp_a.open("w", encoding="utf-8") as fh:
        fh.write("Sample\tn_non_missing_envs\tn_total_cols\tStatus\n")
        for r in audit_rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
    tmp_a.replace(args.out_audit)
    print(f"[Stage01 align] keep_raw={len(keep_raw)} aligned_valid={len(aligned)}")


if __name__ == "__main__":
    main()
