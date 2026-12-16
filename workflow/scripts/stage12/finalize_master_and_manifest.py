#!/usr/bin/env python3
"""Stage 12: Backfill Top 3 prioritized genes into Master_QTL_Consensus_with_Genes.tsv & compile run_manifest.json."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import time
from collections import defaultdict
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--top-genes", required=True)
    p.add_argument("--strat-haps", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--pheno-json", required=True)
    p.add_argument("--lambda-qc", required=True)
    p.add_argument("--env-json", default="")
    p.add_argument("--out-master", required=True)
    p.add_argument("--out-top", required=True)
    p.add_argument("--out-strat", required=True)
    p.add_argument("--out-manifest", required=True)
    args = p.parse_args()

    by_qtl = defaultdict(list)
    if Path(args.top_genes).is_file():
        with open(args.top_genes, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sym = f" ({r['Known_Symbol']})" if r["Known_Symbol"] != "-" else ""
                by_qtl[r["QTL_ID"]].append(f"{r['Gene_ID']}{sym} [{r['Evidence_Dimensions_Met']}*/PIP={r['Max_PIP']}]")

    rows = []
    hdr = []
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        hdr = list(rd.fieldnames or []) + ["Top_Prioritized_Genes"]
        for r in rd:
            r["Top_Prioritized_Genes"] = "; ".join(by_qtl.get(r["QTL_ID"], [])) or (
                "Tier3_NotFinemapped" if r["Evidence_Tier"] == "Tier 3" else "No_Prioritized_Gene"
            )
            rows.append(r)

    tmp_m = Path(args.out_master + ".tmp")
    tmp_m.parent.mkdir(parents=True, exist_ok=True)
    with tmp_m.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    tmp_m.replace(args.out_master)

    # Atomic copy of Top genes & Stratified haps into Stage 12 delivery directory
    for src, dst in ((args.top_genes, args.out_top), (args.strat_haps, args.out_strat)):
        t = Path(dst + ".tmp")
        t.write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")
        t.replace(dst)

    cfg_sha = hashlib.sha256(Path(args.config).read_bytes()).hexdigest()
    manifest = {
        "pipeline_version": "3.4.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "config_path": str(Path(args.config).resolve()),
        "config_sha256": cfg_sha,
        "qc_metrics": json.loads(Path(args.qc_json).read_text(encoding="utf-8")),
        "phenotype_audit": json.loads(Path(args.pheno_json).read_text(encoding="utf-8")),
        "env_versions": json.loads(Path(args.env_json).read_text(encoding="utf-8")) if args.env_json and Path(args.env_json).is_file() else "Not_Recorded_Before_Run",
        "qtl_tier_counts": {t: sum(1 for r in rows if r.get("Evidence_Tier") == t) for t in ("Tier 1", "Tier 2", "Tier 3")},
    }
    tmp_mf = Path(args.out_manifest + ".tmp")
    tmp_mf.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp_mf.replace(args.out_manifest)
    print(f"[Stage12 finalize] wrote {args.out_master} and {args.out_manifest}")


if __name__ == "__main__":
    main()
