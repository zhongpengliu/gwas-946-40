#!/usr/bin/env python3
"""Stage 12: Aggregate Master_QTL_Consensus_with_Genes.tsv and pipeline status across all traits."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--traits-dir", required=True)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--downstream-tag", default="")
    p.add_argument("--out-qtl", required=True)
    p.add_argument("--out-summary", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")
    return args


def main():
    args = parse_args()
    traits = [t.strip() for t in args.traits_csv.split(",") if t.strip()]
    if not traits or len(set(traits)) != len(traits):
        raise ValueError("Expected a nonempty list of unique traits")
    tdir = Path(args.traits_dir)

    all_qtl_rows = []
    qtl_hdr = None
    summary_rows = []

    def read_trait(tr):
        rows = []
        s12 = tdir / tr / args.downstream_tag / "Stage12_Final_Delivery"
        m_file = s12 / "Master_QTL_Consensus_with_Genes.tsv"
        g_file = s12 / "Top_Candidate_Genes_Per_QTL.tsv"
        r_file = s12 / "Final_Integrated_GWAS_Report.md"
        manifest = json.loads((s12 / "run_manifest.json").read_text(encoding="utf-8"))
        if manifest["trait"] != tr or manifest["downstream_tag"] != args.downstream_tag:
            raise ValueError(f"Trait or analysis tag mismatch: {s12}")

        for required in (m_file, g_file, r_file):
            if not required.is_file():
                raise FileNotFoundError(required)
        t1 = t2 = t3 = 0
        with m_file.open(newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            if not {"Regional_Tier", "Model_Lead_r2", "Evidence_Tier", "N_Hom_Minor_Pheno", "N_Called_Pheno", "F_MISS_Pheno"}.issubset(rd.fieldnames or []):
                raise ValueError(f"Outdated QTL summary: {m_file}")
            header = ["Trait", *rd.fieldnames]
            for row in rd:
                tier = row.get("Evidence_Tier", "")
                if tier == "Tier 1":
                    t1 += 1
                elif tier == "Tier 2":
                    t2 += 1
                elif tier == "Tier 3":
                    t3 += 1
                else:
                    raise ValueError(f"Unknown QTL tier {tier!r} in {m_file}")
                row_out = {"Trait": tr}
                row_out.update(row)
                rows.append(row_out)

        with g_file.open(newline="", encoding="utf-8") as fh:
            n_top_genes = sum(1 for _ in csv.DictReader(fh, delimiter="\t"))

        summary = {
            "Trait": tr,
            "Tier1_QTLs": t1,
            "Tier2_QTLs": t2,
            "Tier3_QTLs": t3,
            "Total_QTLs": t1 + t2 + t3,
            "Top_Candidate_Genes": n_top_genes,
            "REMMAX_Fit": manifest["remmax_variance_fit"],
            "BLUPmrMLM_Fit": manifest["blup_variance_fit"],
            "Fast3_Notes": ",".join(manifest["fast3_fit_notes"]) or "NONE_REPORTED",
            "Report_Exists": "Yes",
            "Delivery_Dir": str(s12),
        }
        return header, rows, summary

    with ThreadPoolExecutor(max_workers=min(args.workers, len(traits))) as pool:
        for header, rows, summary in pool.map(read_trait, traits):
            if qtl_hdr is not None and qtl_hdr != header:
                raise ValueError(f"Inconsistent QTL schema for {summary['Trait']}")
            qtl_hdr = header
            all_qtl_rows.extend(rows)
            summary_rows.append(summary)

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

    # Emit Tier x InterChr_LD_Status cross-tabulation for transparent QC auditing
    ld_statuses = ["PASS", "WARN_InterChrLD", "LD_NOT_TESTED", "LD_CALC_FAILED", "LD_PARTIAL_MISSING", "SNP_NOT_FOUND"]
    ct_rows = []
    for tier in ("Tier 1", "Tier 2", "Tier 3"):
        sub = [r for r in all_qtl_rows if r.get("Evidence_Tier") == tier]
        rec = {"Evidence_Tier": tier, "Total": len(sub)}
        for st in ld_statuses:
            rec[st] = sum(1 for r in sub if r.get("InterChr_LD_Status") == st)
        rec["Other"] = len(sub) - sum(rec[st] for st in ld_statuses)
        ct_rows.append(rec)
    ct_path = out_q.parent / (out_q.stem.replace("Master_QTL_Summary", "Tier_x_LD_CrossTab") + ".tsv")
    if ct_path == out_q:
        ct_path = out_q.with_suffix(".tier_ld.tsv")
    tmp_ct = Path(str(ct_path) + ".tmp")
    with tmp_ct.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Evidence_Tier", "Total"] + ld_statuses + ["Other"], delimiter="\t")
        w.writeheader()
        w.writerows(ct_rows)
    tmp_ct.replace(ct_path)

    print(f"[Stage12 all traits] traits={len(traits)} total_qtls={len(all_qtl_rows)} tier_x_ld={ct_path}")


if __name__ == "__main__":
    main()
