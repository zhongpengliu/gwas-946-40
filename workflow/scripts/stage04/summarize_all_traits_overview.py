#!/usr/bin/env python3
"""Stage 04: Summarize Camp A GWAS overview across all traits."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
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

    lam_map = defaultdict(dict)
    bonf_map = defaultdict(dict)
    sugg_map = defaultdict(dict)
    with open(args.lambda_qc, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            tr = r["Trait"]
            md = r["Model"]
            lam_map[tr][md] = r["Lambda_GC"]
            bonf_map[tr][md] = int(r["N_Bonf"])
            sugg_map[tr][md] = int(r["N_Sugg_Total"])

    rows = []
    for tr in traits:
        best_p = None
        best_snp = "NA"
        best_chr = "NA"
        best_bp = "NA"
        best_model = "NA"
        total_bonf = 0
        models_with_bonf = []
        for md in models:
            nb = bonf_map.get(tr, {}).get(md, 0)
            total_bonf += nb
            if nb > 0:
                models_with_bonf.append(md)
            sig_f = std_dir / f"{md}.{tr}.sig.tsv"
            if sig_f.is_file():
                with sig_f.open(newline="", encoding="utf-8") as sfh:
                    for sr in csv.DictReader(sfh, delimiter="\t"):
                        try:
                            pv = float(sr["P"])
                        except (KeyError, ValueError):
                            continue
                        if best_p is None or pv < best_p:
                            best_p = pv
                            best_snp = sr.get("SNP", "NA")
                            best_chr = sr.get("CHR", "NA")
                            best_bp = sr.get("BP", "NA")
                            best_model = md
        lam_str = ";".join(f"{m}:{lam_map.get(tr, {}).get(m, 'NA')}" for m in models)
        bonf_str = ";".join(f"{m}:{bonf_map.get(tr, {}).get(m, 0)}" for m in models)
        rows.append({
            "Trait": tr,
            "Models_With_Bonf": ",".join(models_with_bonf) or "None",
            "N_Models_Bonf": len(models_with_bonf),
            "Total_Bonf_SNPs": total_bonf,
            "Best_Model": best_model,
            "Top_SNP": best_snp,
            "Top_CHR": best_chr,
            "Top_BP": best_bp,
            "Min_P": f"{best_p:.3e}" if best_p is not None else "NA",
            "Lambda_By_Model": lam_str,
            "N_Bonf_By_Model": bonf_str,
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
