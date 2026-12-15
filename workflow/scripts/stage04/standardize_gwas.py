#!/usr/bin/env python3
"""Stage 04: Standardize EMMAX, GEMMA, and rMVP-MLM outputs into canonical 10-column TSV + dynamic sig + lambda_GC."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


STD_HDR = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "STAT", "MODEL"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--model", required=True, choices=["emmax", "emmax_cov", "gemma_lmm", "rmvp_mlm"])
    p.add_argument("--trait", required=True)
    p.add_argument("--raw-file", required=True)
    p.add_argument("--bim", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--out-gwas", required=True)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-lambda", required=True)
    return p.parse_args()


def median(vals):
    s = sorted(vals)
    n = len(s)
    if n == 0:
        return float("nan")
    mid = n // 2
    return s[mid] if n % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])


def inv_chi2_df1(p: float) -> float:
    """Fast inverse chi2(df=1) via Beasley-Springer-Moro approximation (sufficient for median lambda_GC)."""
    # Exact median only needs P ~ 0.5 -> chisq ~ 0.4549364; solve via erfinv-free rational approx for all p in (0,1)
    from math import erf, sqrt, log
    p = min(max(p, 1e-300), 1.0 - 1e-16)
    target = 1.0 - p
    # Newton-Raphson on z where erf(z/sqrt(2)) = target
    lo, hi = 0.0, 40.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if erf(mid / 1.4142135623730951) < target:
            lo = mid
        else:
            hi = mid
    z = 0.5 * (lo + hi)
    return z * z


def main():
    args = parse_args()
    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    bonf_p = float(qc["bonf_p"])
    sugg_p = float(qc["sugg_p"])
    expected_m = int(qc["n_snps_M"])

    bim_map = {}
    with open(args.bim, encoding="utf-8") as fh:
        for line in fh:
            ps = line.split()
            if len(ps) >= 6:
                chrom = ps[0].replace("Chr", "").replace("chr", "")
                bim_map[ps[1]] = (chrom, ps[3], ps[4], ps[5])  # CHR, BP, A1, A2

    rows = []
    if args.model in ("emmax", "emmax_cov"):
        with open(args.raw_file, encoding="utf-8") as fh:
            for line in fh:
                ps = line.split()
                if len(ps) < 4:
                    continue
                snp = ps[0]
                if snp not in bim_map:
                    continue
                chrom, bp, a1, a2 = bim_map[snp]
                # PLINK --recode 12 codes .bim A1 as 1 and A2 as 2; EMMAX regresses on count of '2' (A2).
                # Negate BETA so standardized BETA/STAT always reflect the effect of A1 (matching GEMMA & rMVP).
                try:
                    beta_val = -float(ps[1])
                    beta = f"{beta_val:.8g}"
                except ValueError:
                    beta_val = None
                    beta = ps[1]
                se = ps[2]
                p_str = ps[-1]
                try:
                    pval = float(p_str)
                except ValueError:
                    continue
                if not math.isfinite(pval) or pval < 0 or pval > 1:
                    continue
                pval = max(pval, 1e-300)
                try:
                    stat = f"{beta_val/float(se):.6g}" if (beta_val is not None and se not in ("0", "NA", "nan")) else "NA"
                except Exception:
                    stat = "NA"
                rows.append((snp, chrom, bp, a1, a2, beta, se, pval, stat, args.model))

    elif args.model == "gemma_lmm":
        with open(args.raw_file, newline="", encoding="utf-8") as fh:
            r = csv.DictReader(fh, delimiter="\t")
            for row in r:
                snp = row.get("rs", "")
                if snp not in bim_map and not row.get("chr"):
                    continue
                chrom = str(row.get("chr", "")).replace("Chr", "").replace("chr", "")
                bp = row.get("ps", "")
                a1 = row.get("allele1", bim_map.get(snp, ("", "", "", ""))[2])
                a2 = row.get("allele0", bim_map.get(snp, ("", "", "", ""))[3])
                beta = row.get("beta", "NA")
                se = row.get("se", "NA")
                try:
                    pval = float(row.get("p_wald", "nan"))
                except ValueError:
                    continue
                if not math.isfinite(pval) or pval < 0 or pval > 1:
                    continue
                pval = max(pval, 1e-300)
                try:
                    stat = f"{float(beta)/float(se):.6g}"
                except Exception:
                    stat = "NA"
                rows.append((snp, chrom, bp, a1, a2, beta, se, pval, stat, args.model))

    elif args.model == "rmvp_mlm":
        with open(args.raw_file, newline="", encoding="utf-8") as fh:
            r = csv.DictReader(fh)
            fmap = {k.strip('"'): k for k in (r.fieldnames or [])}
            c_snp = fmap["SNP"]
            c_chr = fmap.get("CHROM", fmap.get("CHR"))
            c_bp = fmap.get("POS", fmap.get("BP"))
            c_ref = fmap.get("REF")
            c_alt = fmap.get("ALT")
            c_eff = fmap.get("Effect")
            c_se = fmap.get("SE")
            p_cand = [k for k in (r.fieldnames or []) if k.strip('"').endswith(".MLM") or k.strip('"') == "P"]
            c_p = p_cand[-1]
            for row in r:
                snp = row[c_snp].strip('"')
                chrom = row[c_chr].strip('"').replace("Chr", "").replace("chr", "")
                bp = row[c_bp].strip('"')
                a1 = row[c_alt].strip('"') if c_alt else bim_map.get(snp, ("", "", "", ""))[2]
                a2 = row[c_ref].strip('"') if c_ref else bim_map.get(snp, ("", "", "", ""))[3]
                beta = row[c_eff].strip('"') if c_eff else "NA"
                se = row[c_se].strip('"') if c_se else "NA"
                try:
                    pval = float(row[c_p].strip('"'))
                except ValueError:
                    continue
                if not math.isfinite(pval) or pval < 0 or pval > 1:
                    continue
                pval = max(pval, 1e-300)
                try:
                    stat = f"{float(beta)/float(se):.6g}"
                except Exception:
                    stat = "NA"
                rows.append((snp, chrom, bp, a1, a2, beta, se, pval, stat, args.model))

    for outp in (args.out_gwas, args.out_sig, args.out_lambda):
        Path(outp).parent.mkdir(parents=True, exist_ok=True)

    tmp_g = Path(args.out_gwas + ".tmp")
    tmp_s = Path(args.out_sig + ".tmp")
    n_bonf = n_sugg = 0
    # Compute lambda_GC from median(P) cleanly without computing inverse chi2 for 4.7M SNPs!
    # Monotonicity of chi2_df1 means median(chi2(P)) == chi2_df1(median(P)) identically!
    p_med = median([x[7] for x in rows])
    lambda_gc = inv_chi2_df1(p_med) / 0.4549364036741827 if rows and math.isfinite(p_med) else float("nan")

    with tmp_g.open("w", encoding="utf-8") as fg, tmp_s.open("w", encoding="utf-8") as fs:
        fg.write("\t".join(STD_HDR) + "\n")
        fs.write("\t".join(STD_HDR + ["TIER"]) + "\n")
        for r in rows:
            line = "\t".join([str(r[0]), str(r[1]), str(r[2]), str(r[3]), str(r[4]), str(r[5]), str(r[6]), f"{r[7]:.6e}", str(r[8]), r[9]])
            fg.write(line + "\n")
            if r[7] < sugg_p:
                tier = "Bonferroni" if r[7] < bonf_p else "Suggestive"
                if tier == "Bonferroni":
                    n_bonf += 1
                else:
                    n_sugg += 1
                fs.write(line + f"\t{tier}\n")
    tmp_g.replace(args.out_gwas)
    tmp_s.replace(args.out_sig)

    meta = {
        "model": args.model,
        "trait": args.trait,
        "n_snps_tested": len(rows),
        "expected_M": expected_m,
        "snp_count_match": len(rows) == expected_m,
        "lambda_gc": round(lambda_gc, 5) if math.isfinite(lambda_gc) else None,
        "lambda_ok": (0.85 <= lambda_gc <= 1.15) if math.isfinite(lambda_gc) else False,
        "bonf_p": bonf_p,
        "sugg_p": sugg_p,
        "n_bonf": n_bonf,
        "n_sugg_total": n_bonf + n_sugg,
    }
    tmp_l = Path(args.out_lambda + ".tmp")
    tmp_l.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    tmp_l.replace(args.out_lambda)
    print(f"[Stage04 std] {args.model}.{args.trait}: n={len(rows)} lambda={lambda_gc:.4f} bonf={n_bonf} sugg={n_bonf+n_sugg}")


if __name__ == "__main__":
    main()
