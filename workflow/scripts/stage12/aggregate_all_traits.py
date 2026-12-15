#!/usr/bin/env python3
"""Stage 12: Aggregate Master_QTL_Consensus_with_Genes.tsv and pipeline status across all traits."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--traits-dir", required=True)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--downstream-tag", default="")
    p.add_argument("--out-qtl", required=True)
    p.add_argument("--out-summary", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    traits = [t.strip() for t in args.traits_csv.split(",") if t.strip()]
    tdir = Path(args.traits_dir)

    all_qtl_rows = []
    qtl_hdr = None
    summary_rows = []

    for tr in traits:
        s12 = (tdir / tr / args.downstream_tag / "Stage12_Final_Delivery") if args.downstream_tag else (tdir / tr / "Stage12_Final_Delivery")
        m_file = s12 / "Master_QTL_Consensus_with_Genes.tsv"
        g_file = s12 / "Top_Candidate_Genes_Per_QTL.tsv"
        r_file = s12 / "Final_Integrated_GWAS_Report.md"

        t1 = t2 = t3 = 0
        if m_file.is_file():
            with m_file.open(newline="", encoding="utf-8") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                if qtl_hdr is None and rd.fieldnames:
                    qtl_hdr = ["Trait"] + list(rd.fieldnames)
                for row in rd:
                    tier = row.get("Evidence_Tier", "")
                    if tier == "Tier 1":
                        t1 += 1
                    elif tier == "Tier 2":
                        t2 += 1
                    else:
                        t3 += 1
                    row_out = {"Trait": tr}
                    row_out.update(row)
                    all_qtl_rows.append(row_out)

        n_top_genes = 0
        if g_file.is_file():
            with g_file.open(newline="", encoding="utf-8") as fh:
                n_top_genes = sum(1 for _ in csv.DictReader(fh, delimiter="\t"))

        summary_rows.append({
            "Trait": tr,
            "Tier1_QTLs": t1,
            "Tier2_QTLs": t2,
            "Tier3_QTLs": t3,
            "Total_QTLs": t1 + t2 + t3,
            "Top_Candidate_Genes": n_top_genes,
            "Report_Exists": "Yes" if r_file.is_file() else "No",
            "Delivery_Dir": str(s12),
        })

    if qtl_hdr is None:
        qtl_hdr = ["Trait", "QTL_ID", "CHR", "Start", "End", "Evidence_Tier", "Top_Prioritized_Genes"]

    out_q = Path(args.out_qtl)
    out_q.parent.mkdir(parents=True, exist_ok=True)
    tmp_q = Path(str(out_q) + ".tmp")
    with tmp_q.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=qtl_hdr, delimiter="\t")
        w.writeheader()
        w.writerows(all_qtl_rows)
    tmp_q.replace(out_q)

    out_s = Path(args.out_summary)
    tmp_s = Path(str(out_s) + ".tmp")
    with tmp_s.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)
    tmp_s.replace(out_s)

    print(f"[Stage12 all40] traits={len(traits)} total_qtls={len(all_qtl_rows)}")


if __name__ == "__main__":
    main()
