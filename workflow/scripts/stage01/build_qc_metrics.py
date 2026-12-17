#!/usr/bin/env python3
"""Stage 01: Compute dynamic genome-wide thresholds M, Bonferroni, Suggestive, M_eff -> qc_metrics.json."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def count_lines(path: str) -> int:
    with open(path, encoding="utf-8") as fh:
        return sum(1 for line in fh if line.strip())


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--final-bim", required=True)
    p.add_argument("--final-fam", required=True)
    p.add_argument("--meff-prune-in", required=True)
    p.add_argument("--panel30k-bim", required=True)
    p.add_argument("--geno-cut", type=float, required=True)
    p.add_argument("--bonf-alpha", type=float, default=0.05)
    p.add_argument("--sugg-alpha", type=float, default=1.0)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    n_samples = count_lines(args.final_fam)
    m_snps = count_lines(args.final_bim)
    m_eff = count_lines(args.meff_prune_in)
    n_30k = count_lines(args.panel30k_bim)

    if n_samples < 1 or not 0 < m_eff <= m_snps or not 0 < n_30k <= m_snps:
        raise ValueError("Missing or inconsistent samples, LD-pruned panel or marker count")
    metrics = {
        "n_samples": n_samples,
        "n_snps_M": m_snps,
        "bonf_alpha": args.bonf_alpha,
        "sugg_alpha": args.sugg_alpha,
        "bonf_p": args.bonf_alpha / m_snps,
        "sugg_p": args.sugg_alpha / m_snps,
        "m_eff": m_eff,
        "p_eff": args.bonf_alpha / m_eff,
        "panel30k_snps": n_30k,
        "variant_max_missing_geno": args.geno_cut,
        "random_seed": args.seed,
    }
    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    tmp.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    tmp.replace(out)
    print(json.dumps(metrics))


if __name__ == "__main__":
    main()
