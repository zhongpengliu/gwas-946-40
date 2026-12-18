#!/usr/bin/env python3
"""Aggregate model x trait QC. Expected_M always refers to the clean panel."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")

    def read_qc(path):
        return path, json.loads(Path(path).read_text(encoding="utf-8"))

    with ThreadPoolExecutor(max_workers=min(args.workers, len(args.inputs))) as pool:
        records = list(pool.map(read_qc, args.inputs))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    seen = set()
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["Model", "Trait", "N_SNPs_Tested", "Expected_M", "Count_Match", "Lambda_GC",
                         "Lambda_Gate(0.85-1.15)", "Bonf_P", "N_Bonf", "N_Sugg_Total",
                         "Expected_Tested_M", "N_Model_Filtered", "N_Raw", "N_Invalid", "N_Without_SE",
                         "Count_Source", "N_Analyzed", "Top_SNP", "Top_CHR", "Top_BP", "Min_P"])
        for fp, d in records:
            key = d["model"], d["trait"]
            if key in seen:
                raise ValueError(f"Duplicate Stage 04 QC record: {key}")
            seen.add(key)
            if not d.get("top") or d["n_snps_tested"] < 1:
                raise ValueError(f"{fp}: missing full-scan result, regenerate Stage 04 standardized output")
            writer.writerow([
                *key, d["n_snps_tested"], d["expected_M"],
                "PASS" if d["snp_count_match"] else "WARN_COUNT", d["lambda_gc"],
                "PASS" if d["lambda_ok"] else "WARN_LAMBDA", d["bonf_p"], d["n_bonf"], d["n_sugg_total"],
                d["expected_tested_M"], d["n_model_filtered"] if d["n_model_filtered"] is not None else "NA",
                d["n_raw"], d["n_invalid"], d["n_without_se"], d["count_source"], d["n_analyzed"] or "NA",
                d["top"]["snp"], d["top"]["chr"], d["top"]["bp"], d["top"]["p"],
            ])
    tmp.replace(out)


if __name__ == "__main__":
    main()
