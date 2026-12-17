#!/usr/bin/env python3
"""Stage 04: Summarize Camp A GWAS overview across all traits."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--lambda-qc", required=True)
    p.add_argument("--std-dir", required=True)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--models-csv", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    traits = [t.strip() for t in args.traits_csv.split(",") if t.strip()]
    models = [m.strip() for m in args.models_csv.split(",") if m.strip()]
    std_dir = Path(args.std_dir)

    qc = {}
    with open(args.lambda_qc, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = row["Trait"], row["Model"]
            if key in qc:
                raise ValueError(f"Duplicate Stage 04 QC record: {key}")
            qc[key] = row

    rows = []
    for tr in traits:
        by_model = {md: qc[tr, md] for md in models}
        top = min(by_model.values(), key=lambda r: float(r["Min_P"]))
        unique_bonf = set()
        hit_counts = {}
        for md, record in by_model.items():
            path = std_dir / f"{md}.{tr}.sig.tsv"
            with path.open(newline="", encoding="utf-8") as fh:
                ids = {r["SNP"] for r in csv.DictReader(fh, delimiter="\t") if r["TIER"] == "Bonferroni"}
            if len(ids) != int(record["N_Bonf"]):
                raise ValueError(f"{path}: Bonferroni count differs from model QC")
            hit_counts[md] = len(ids)
            unique_bonf.update(ids)
        models_with_bonf = [md for md, count in hit_counts.items() if count]
        rows.append({
            "Trait": tr,
            "Models_With_Bonf": ",".join(models_with_bonf) or "None",
            "N_Models_Bonf": len(models_with_bonf),
            "Total_Bonf_SNPs": len(unique_bonf),
            "Best_Model": top["Model"],
            "Top_SNP": top["Top_SNP"],
            "Top_CHR": top["Top_CHR"],
            "Top_BP": top["Top_BP"],
            "Min_P": top["Min_P"],
            "Lambda_By_Model": ";".join(f"{m}:{r['Lambda_GC']}" for m, r in by_model.items()),
            "N_Bonf_By_Model": ";".join(f"{m}:{n}" for m, n in hit_counts.items()),
            "N_Bonf_Model_Hits": sum(hit_counts.values()),
        })

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["Trait"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(out)
    print(f"[Stage04 overview] wrote {len(rows)} traits -> {out}")


if __name__ == "__main__":
    main()
