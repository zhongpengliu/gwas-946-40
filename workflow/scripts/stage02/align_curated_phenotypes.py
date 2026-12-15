#!/usr/bin/env python3
"""Stage 02: Lightweight alignment of pre-curated 946 multi-trait phenotypes to Stage 01 clean.fam."""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import statistics
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--traits-table", required=True)
    p.add_argument("--heritability-table", required=True)
    p.add_argument("--clean-fam", required=True)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--out-dir", required=True)
    return p.parse_args()


def to_float(val: str):
    s = str(val or "").strip()
    if not s or s.upper() in ("NA", "NAN", "NULL", "."):
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    by_trait_dir = out_dir / "traits_by_name"
    by_trait_dir.mkdir(parents=True, exist_ok=True)

    traits_req = [t.strip() for t in args.traits_csv.split(",") if t.strip()]
    if not traits_req:
        raise SystemExit("No traits specified in --traits-csv")

    clean_taxa = []
    with open(args.clean_fam, encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) >= 2:
                clean_taxa.append(parts[1])

    phe_by_taxa = {}
    with open(args.traits_table, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        hdr = list(rd.fieldnames or [])
        if not hdr:
            raise SystemExit(f"Empty traits table: {args.traits_table}")
        id_col = hdr[0]
        missing_cols = [t for t in traits_req if t not in hdr]
        if missing_cols:
            raise SystemExit(f"Missing requested trait columns in {args.traits_table}: {missing_cols}")
        for row in rd:
            sid = str(row.get(id_col, "")).strip()
            if sid:
                phe_by_taxa[sid] = row

    missing_taxa = [t for t in clean_taxa if t not in phe_by_taxa]
    if missing_taxa:
        raise SystemExit(f"{len(missing_taxa)} clean_fam samples absent from traits_table, e.g. {missing_taxa[:5]}")

    # Copy heritability summary table
    h2_map = {}
    with open(args.heritability_table, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            col = r.get("output_col", "").strip()
            h2s = r.get("H2", "").strip()
            if col and h2s not in ("", "NA"):
                try:
                    h2_map[col] = round(float(h2s), 4)
                except ValueError:
                    pass
    herit_dst = out_dir / "traits_rep.varcor_Heritability.txt"
    tmp_h = Path(str(herit_dst) + ".tmp")
    shutil.copyfile(args.heritability_table, tmp_h)
    tmp_h.replace(herit_dst)

    # Write traits.clean.tsv atomically
    mat_dst = out_dir / "traits.clean.tsv"
    tmp_m = Path(str(mat_dst) + ".tmp")
    with tmp_m.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(["Taxa"] + traits_req) + "\n")
        for sid in clean_taxa:
            r = phe_by_taxa[sid]
            vals = []
            for t in traits_req:
                v = to_float(r.get(t, ""))
                vals.append("NA" if v is None else f"{v:g}")
            fh.write("\t".join([sid] + vals) + "\n")
    tmp_m.replace(mat_dst)

    # Write per-trait files & summary stats
    stats_dst = out_dir / "traits_check.stats-pvalue.txt"
    tmp_s = Path(str(stats_dst) + ".tmp")
    with tmp_s.open("w", encoding="utf-8") as sfh:
        sfh.write("phenotype\tn_non_missing\tn_missing\tmean\tsd\tmin\tmax\n")
        for t in traits_req:
            tf = by_trait_dir / f"trait.{t}.txt"
            tmp_tf = Path(str(tf) + ".tmp")
            valid_vals = []
            with tmp_tf.open("w", encoding="utf-8") as tfh:
                for sid in clean_taxa:
                    v = to_float(phe_by_taxa[sid].get(t, ""))
                    if v is None:
                        tfh.write(f"{sid}\tNA\n")
                    else:
                        valid_vals.append(v)
                        tfh.write(f"{sid}\t{v:g}\n")
            tmp_tf.replace(tf)
            n_val = len(valid_vals)
            n_miss = len(clean_taxa) - n_val
            m = statistics.mean(valid_vals) if n_val > 0 else float("nan")
            sd = statistics.stdev(valid_vals) if n_val > 1 else float("nan")
            lo = min(valid_vals) if n_val > 0 else float("nan")
            hi = max(valid_vals) if n_val > 0 else float("nan")
            sfh.write(f"{t}\t{n_val}\t{n_miss}\t{m:.4f}\t{sd:.4f}\t{lo:.4f}\t{hi:.4f}\n")
    tmp_s.replace(stats_dst)

    warn_dst = out_dir / "PHENOTYPE_SHIFT_WARNING.txt"
    tmp_w = Path(str(warn_dst) + ".tmp")
    tmp_w.write_text("Curated 946 multi-trait input from Phenotype_curation; pre-cleaned and BLUP-modeled.\n", encoding="utf-8")
    tmp_w.replace(warn_dst)

    audit_dst = out_dir / "phenotype_audit.json"
    tmp_a = Path(str(audit_dst) + ".tmp")
    audit = {
        "n_samples": len(clean_taxa),
        "n_traits": len(traits_req),
        "heritability_H2": "See_per_trait_H2",
        "heritability_by_trait": {t: h2_map.get(t, "SingleEnv_NA") for t in traits_req},
        "collapsed_shift_locs": [],
    }
    tmp_a.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp_a.replace(audit_dst)
    print(f"[Stage02 align] aligned {len(clean_taxa)} samples x {len(traits_req)} traits.")


if __name__ == "__main__":
    main()
