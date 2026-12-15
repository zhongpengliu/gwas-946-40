#!/usr/bin/env python3
"""Stage 06: Apply exact full-set M_pair = N*(N-1)/2 Bonferroni & BH-FDR to REMMAX AA pairs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def find_col(hdr: list[str], *cands):
    low = {h.lower(): i for i, h in enumerate(hdr)}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--bim-30k", required=True)
    p.add_argument("--fdr-alpha", type=float, default=0.05)
    p.add_argument("--exploratory-p", type=float, default=1.0e-8)
    p.add_argument("--out-tsv", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()

    n_snps = sum(1 for line in open(args.bim_30k, encoding="utf-8") if line.strip())
    m_pair = n_snps * (n_snps - 1) // 2
    bonf_pair = 0.05 / m_pair if m_pair > 0 else 1.0

    raw_dir = Path(args.raw_dir)
    cands = sorted([p for p in raw_dir.glob("epiAA*") if p.is_file() and not p.name.endswith((".var.txt", ".done", ".random_pair"))],
                   key=lambda x: x.stat().st_size, reverse=True)

    pairs = []
    src_file = str(cands[0]) if cands else ""
    if cands and cands[0].stat().st_size > 0:
        with cands[0].open(encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().split()
            if hdr:
                i_id0 = find_col(hdr, "snp0_ID", "SNP1", "snp_0")
                i_c0 = find_col(hdr, "snp0_chr", "CHR1")
                i_b0 = find_col(hdr, "snp0_bp", "BP1")
                i_id1 = find_col(hdr, "snp1_ID", "SNP2", "snp_1")
                i_c1 = find_col(hdr, "snp1_chr", "CHR2")
                i_b1 = find_col(hdr, "snp1_bp", "BP2")
                i_eff = find_col(hdr, "eff", "effect")
                i_chi = find_col(hdr, "chi", "chi2")
                i_p = find_col(hdr, "p", "p_app", "pvalue")
                for line in fh:
                    ps = line.split()
                    if not ps or i_p is None or i_p >= len(ps):
                        continue
                    try:
                        pv = float(ps[i_p])
                    except ValueError:
                        continue
                    pairs.append({
                        "SNP1": ps[i_id0] if i_id0 is not None else "",
                        "CHR1": ps[i_c0] if i_c0 is not None else "",
                        "BP1": ps[i_b0] if i_b0 is not None else "",
                        "SNP2": ps[i_id1] if i_id1 is not None else "",
                        "CHR2": ps[i_c1] if i_c1 is not None else "",
                        "BP2": ps[i_b1] if i_b1 is not None else "",
                        "EFF": ps[i_eff] if i_eff is not None else "NA",
                        "CHI": ps[i_chi] if i_chi is not None else "NA",
                        "P": pv,
                    })

    pairs.sort(key=lambda x: x["P"])
    bh_vals = [min(1.0, (rec["P"] * m_pair) / (idx + 1)) for idx, rec in enumerate(pairs)] if m_pair > 0 else []
    for i in range(len(bh_vals) - 2, -1, -1):
        bh_vals[i] = min(bh_vals[i], bh_vals[i + 1])

    out = Path(args.out_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    n_bonf = n_fdr = n_exp = 0
    with tmp.open("w", encoding="utf-8") as fh:
        fh.write("SNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tEFF\tCHI\tP\tBH_FDR_FullSet\tSIG_BONF\tSIG_BH_FDR\tEXPLORATORY_1E8\n")
        for rec, fdr in zip(pairs, bh_vals):
            s_bonf = "Yes" if rec["P"] < bonf_pair else "No"
            s_fdr = "Yes" if fdr < args.fdr_alpha else "No"
            s_exp = "Yes" if rec["P"] < args.exploratory_p else "No"
            if s_bonf == "Yes":
                n_bonf += 1
            if s_fdr == "Yes":
                n_fdr += 1
            if s_exp == "Yes":
                n_exp += 1
            fh.write(f"{rec['SNP1']}\t{rec['CHR1']}\t{rec['BP1']}\t{rec['SNP2']}\t{rec['CHR2']}\t{rec['BP2']}\t"
                     f"{rec['EFF']}\t{rec['CHI']}\t{rec['P']:.6e}\t{fdr:.6e}\t{s_bonf}\t{s_fdr}\t{s_exp}\n")
    tmp.replace(out)

    audit = {
        "model": "remmax_aa",
        "source_file": src_file,
        "n_snps_30k": n_snps,
        "M_pairs": m_pair,
        "bonf_p_fullset": bonf_pair,
        "fdr_alpha": args.fdr_alpha,
        "exploratory_p": args.exploratory_p,
        "n_prefiltered_pairs": len(pairs),
        "n_sig_bonf": n_bonf,
        "n_sig_bh_fdr": n_fdr,
        "n_exploratory_1e8": n_exp,
    }
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    print(f"[Stage06 REMMAX] M_pair={m_pair:,} bonf={n_bonf} fdr={n_fdr} exp1e-8={n_exp}")


if __name__ == "__main__":
    main()
