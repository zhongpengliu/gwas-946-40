#!/usr/bin/env python3
"""Stage 09: Raw unimputed VCF depth audit for Tier 1/2 leads + Complete-Case check for F_MISS > 0.10."""
from __future__ import annotations

import argparse
import csv
import math
import statistics
import subprocess
from pathlib import Path


def ols_p(y: list[float], x: list[float]) -> tuple[float, float]:
    n = len(y)
    if n < 10 or len(set(x)) < 2:
        return 0.0, 1.0
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    syy = sum((yi - my) ** 2 for yi in y)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    if sxx <= 0 or syy <= 0:
        return 0.0, 1.0
    r2 = min(0.999999, max(0.0, (sxy * sxy) / (sxx * syy)))
    t2 = (n - 2) * r2 / (1.0 - r2)
    # Normal tail approx sufficient when t2 is large; exact Student-t sf via incomplete beta/scipy if present
    try:
        from scipy import stats
        return sxy / sxx, float(stats.t.sf(math.sqrt(t2), df=n - 2) * 2.0)
    except Exception:
        z = math.sqrt(t2)
        p = math.erfc(z / math.sqrt(2.0))
        return sxy / sxx, max(p, 1e-300)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--master-qtl", required=True)
    p.add_argument("--raw-vcf", required=True)
    p.add_argument("--clean-fam", required=True)
    p.add_argument("--pheno-tsv", required=True)
    p.add_argument("--primary-trait", default="HD_BLUP")
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--out-depth", required=True)
    p.add_argument("--out-cc", required=True)
    args = p.parse_args()

    fam_iids = [l.split()[1] for l in open(args.clean_fam, encoding="utf-8") if l.strip()]
    phe_map = {}
    with open(args.pheno_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                phe_map[r["Taxa"]] = float(r[args.primary_trait])
            except Exception:
                pass

    t12 = []
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Evidence_Tier"] in ("Tier 1", "Tier 2"):
                t12.append(r)

    depth_lines = ["QTL_ID\tRep_SNP\tCHR\tRep_BP\tN_Samples\tRaw_Call_Rate\tN_00\tN_01\tN_11\tN_Miss\tMedian_DP\tFrac_DP_ge4\n"]
    cc_lines = ["QTL_ID\tRep_SNP\tLead_F_MISS\tMiss_Audit_Note\tN_Complete\tCompleteCase_Beta\tCompleteCase_P\n"]

    s_csv = ",".join(fam_iids)
    for q in t12:
        ch, bp, snp = f"Chr{q['CHR']}", q["Rep_BP"], q["Rep_SNP"]
        cmd = ["singularity", "exec", "-B", args.bind, args.sif, "bcftools", "query", "-s", s_csv,
               "-r", f"{ch}:{bp}-{bp}", "-f", "[%SAMPLE\t%GT\t%DP\n]", args.raw_vcf]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=False)
        n00 = n01 = n11 = nmiss = 0
        dps = []
        y_cc, x_cc = [], []
        for line in res.stdout.splitlines():
            ps = line.split("\t")
            if len(ps) < 3:
                continue
            sid, gt, dp_s = ps[0], ps[1], ps[2]
            try:
                dp = float(dp_s)
                if math.isfinite(dp):
                    dps.append(dp)
            except Exception:
                pass
            dos = None
            if gt in ("0/0", "0|0"):
                n00 += 1; dos = 0.0
            elif gt in ("0/1", "1/0", "0|1", "1|0"):
                n01 += 1; dos = 1.0
            elif gt in ("1/1", "1|1"):
                n11 += 1; dos = 2.0
            else:
                nmiss += 1
            if dos is not None and sid in phe_map:
                y_cc.append(phe_map[sid])
                x_cc.append(dos)

        tot = n00 + n01 + n11 + nmiss
        cr = (n00 + n01 + n11) / tot if tot > 0 else 0.0
        med_dp = statistics.median(dps) if dps else 0.0
        dp4 = sum(d >= 4 for d in dps) / len(dps) if dps else 0.0
        depth_lines.append(f"{q['QTL_ID']}\t{snp}\t{q['CHR']}\t{bp}\t{tot}\t{cr:.4f}\t{n00}\t{n01}\t{n11}\t{nmiss}\t{med_dp:.1f}\t{dp4:.4f}\n")

        if q.get("Miss_Audit_Note") == "NOTE_MISS_10_25" or float(q.get("Lead_F_MISS", 0.0)) > 0.10:
            beta_cc, p_cc = ols_p(y_cc, x_cc)
            cc_lines.append(f"{q['QTL_ID']}\t{snp}\t{q['Lead_F_MISS']}\t{q['Miss_Audit_Note']}\t{len(y_cc)}\t{beta_cc:.4f}\t{p_cc:.4e}\n")

    for path, content in ((args.out_depth, depth_lines), (args.out_cc, cc_lines)):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_text("".join(content), encoding="utf-8")
        tmp.replace(path)
    print(f"[Stage09 depth_audit] audited {len(t12)} Tier 1/2 leads.")


if __name__ == "__main__":
    main()
