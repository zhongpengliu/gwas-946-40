#!/usr/bin/env python3
"""Stage 09. Audit raw depth and refit high-missingness leads using GEMMA Q+K."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import vcf_chrom

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from vcf_depth import has_format_dp, parse_depth
else:
    from ..vcf_depth import has_format_dp, parse_depth


def query_lead(prefix, vcf, snp, chrom, bp, iids, has_dp):
    # Stage 01 assigns unique IDs even when several records share a position.
    fmt = "[%ID\t%REF\t%ALT\t%SAMPLE\t%GT\t" + ("%DP" if has_dp else ".") + "\n]"
    cmd = [*prefix, "bcftools", "query", "-s", ",".join(iids), "-r", f"{chrom}:{bp}-{bp}",
           "-f", fmt, vcf]
    rows = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True).stdout
    calls, alleles = {}, set()
    depths = []
    for line in rows.splitlines():
        variant, ref, alt, iid, gt, dp = line.split("\t")
        if variant != snp:
            continue
        if iid in calls:
            raise ValueError(f"{snp}: duplicate VCF call for {iid}")
        alleles.add((ref, alt))
        gt = gt.replace("|", "/")
        calls[iid] = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}.get(gt, np.nan)
        depth = parse_depth(dp) if has_dp else None
        if depth is not None:
            depths.append(depth)
    if calls.keys() != set(iids) or len(alleles) != 1:
        raise ValueError(f"{snp}: missing or inconsistent VCF variant/sample set")
    ref, alt = alleles.pop()
    if ref == alt or "," in alt or "." in (ref, alt):
        raise ValueError(f"{snp}: expected a biallelic variant")
    return ref, alt, np.array([calls[i] for i in iids], dtype=float), depths


def oriented_result(a1, a2, beta, se, p, ref, alt):
    """Orient both analyses to raw ALT. Reject arbitrary or missing alleles."""
    if (a1, a2) not in ((alt, ref), (ref, alt)):
        return "ALLELE_MISMATCH", "NA", "NA", "NA"
    try:
        beta, se, p = float(beta), float(se), float(p)
        if math.isfinite(beta) and math.isfinite(se) and se > 0 and 0 <= p <= 1:
            return "OK", beta if a1 == alt else -beta, se, p
    except (ValueError, TypeError):
        pass
    return "INVALID_ESTIMATE", "NA", "NA", "NA"


def complete_case(prefix, directory, kin, q_path, q, snp, ref, alt, x, y):
    """Keep the Stage 03 FAM order. Mask the response for every missing genotype.

    GEMMA subsets K and Q by nonmissing phenotype, avoiding mean imputation.
    """
    keep = np.isfinite(x) & np.isfinite(y)
    n = int(keep.sum())
    na = ("NA", "NA", "NA")
    if n < max(10, q.shape[1] + 2):
        return n, "INSUFFICIENT_N", *na
    design = np.column_stack((q[keep], x[keep]))
    if np.linalg.matrix_rank(design) != design.shape[1]:
        return n, "NOT_ESTIMABLE", *na
    if np.linalg.matrix_rank(np.column_stack((design, y[keep]))) == design.shape[1]:
        return n, "ZERO_RESIDUAL_VARIANCE", *na
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        work = Path(tmp).resolve()
        geno, phe = work / "geno.txt", work / "pheno.txt"
        dosage = [str(int(v)) if math.isfinite(v) else "NA" for v in x]
        geno.write_text(",".join([snp, alt, ref, *dosage]) + "\n")
        phe.write_text("".join(f"{v}\n" if valid else "NA\n" for v, valid in zip(y, keep)))
        cmd = [*prefix, "gemma", "-g", str(geno), "-p", str(phe), "-k", kin, "-c", q_path,
               "-lmm", "1", "-miss", "0", "-maf", "0.01", "-hwe", "0",
               "-outdir", str(work), "-o", "cc"]
        run = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, check=False)
        assoc = work / "cc.assoc.txt"
        if run.returncode or not assoc.is_file():
            print(f"{snp}: GEMMA failed ({run.returncode})\n{run.stdout}", file=sys.stderr)
            return n, "FAILED_GEMMA", *na
        count = re.search(r"number of analyzed individuals\s*=\s*(\d+)", run.stdout)
        if not count or int(count.group(1)) != n:
            return n, "SAMPLE_COUNT_MISMATCH", *na
        with assoc.open() as fh:
            hits = list(csv.DictReader(fh, delimiter="\t"))
        if len(hits) != 1 or hits[0].get("rs") != snp or hits[0].get("n_miss") != "0":
            return n, "NO_VALID_ASSOCIATION", *na
        hit = hits[0]
        return n, *oriented_result(hit.get("allele1"), hit.get("allele0"), hit.get("beta"),
                                   hit.get("se"), hit.get("p_wald"), ref, alt)


def primary_results(path, targets):
    """Scan the primary GEMMA file once, only if comparisons are needed."""
    results = {}
    if targets:
        with open(path, encoding="utf-8") as fh:
            header = fh.readline().rstrip().split("\t")
            for line in fh:
                snp = line.partition("\t")[0]
                if snp in targets:
                    if snp in results:
                        raise ValueError(f"Duplicate primary GEMMA estimate for {snp}")
                    results[snp] = dict(zip(header, line.rstrip().split("\t")))
    return results


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", type=Path)
    for name in ("master-qtl", "raw-vcf", "clean-fam", "pheno-tsv", "sif", "kin", "q-gemma",
                 "gwas-gemma", "out-depth", "out-cc"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--primary-trait", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--container", choices=("singularity","apptainer"), default="singularity")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    args.cfg = yaml.safe_load(args.config.read_text()) if args.config else {}
    if args.workers < 1:
        p.error("workers must be positive")
    prefix = [args.container, "exec", "-B", args.bind, args.sif]
    with open(args.clean_fam, encoding="utf-8") as fh:
        iids = [line.split()[1] for line in fh if line.strip()]
    with open(args.pheno_tsv, newline="", encoding="utf-8") as fh:
        phenos = list(csv.DictReader(fh, delimiter="\t"))
    if len(set(iids)) != len(iids) or [r["Taxa"] for r in phenos] != iids:
        raise ValueError("Stage 02 phenotype rows must match unique clean FAM IIDs in order")
    values = [r[args.primary_trait] for r in phenos]
    y = np.array([np.nan if v in ("", "NA", ".") else float(v) for v in values])
    with open(args.master_qtl, newline="", encoding="utf-8") as fh:
        t12 = [r for r in csv.DictReader(fh, delimiter="\t") if r["Evidence_Tier"] in ("Tier 1", "Tier 2")]
    targets = {r["Rep_SNP"] for r in t12 if r["Miss_Audit_Note"] == "NOTE_MISS_10_25"
               or float(r["Lead_F_MISS"]) > 0.10}
    primary = primary_results(args.gwas_gemma, targets)
    if targets:
        cov = np.loadtxt(args.q_gemma, ndmin=2)
        kin = np.loadtxt(args.kin, ndmin=2)
        if (cov.shape[0] != len(iids) or kin.shape != (len(iids), len(iids))
                or not np.isfinite(cov).all() or not np.isfinite(kin).all()
                or not np.allclose(cov[:, 0], 1) or not np.allclose(kin, kin.T)):
            raise ValueError("Invalid Stage 03 Q/K matrices for clean FAM")

    has_dp = has_format_dp(prefix, args.raw_vcf) if t12 else False
    depth_rows = [("QTL_ID", "Rep_SNP", "CHR", "Rep_BP", "N_Samples", "Raw_Call_Rate", "N_00", "N_01",
                   "N_11", "N_Miss", "Median_DP", "Frac_DP_ge4", "N_DP_Observed", "Depth_Status")]
    cc_rows = [("QTL_ID", "Rep_SNP", "Lead_F_MISS", "Miss_Audit_Note", "N_Complete", "CompleteCase_Beta",
                "CompleteCase_P", "CompleteCase_SE", "CompleteCase_Status", "CompleteCase_A1", "A2",
                "Primary_GEMMA_Status", "Primary_GEMMA_Beta", "Primary_GEMMA_SE", "Primary_GEMMA_P")]
    directory = Path(args.out_cc).parent
    directory.mkdir(parents=True, exist_ok=True)

    def audit(row):
        snp, bp = row["Rep_SNP"], row["Rep_BP"]
        ch = vcf_chrom(args.cfg, row["CHR"], "keep")
        ref, alt, x, dps = query_lead(prefix, args.raw_vcf, snp, ch, bp, iids, has_dp)
        depth_status = ("FORMAT_DP_ABSENT" if not has_dp else "NO_OBSERVED_DP" if not dps
                        else "PARTIAL_DP" if len(dps) < len(x) else "OK")
        nmiss = int(np.isnan(x).sum())
        depth = (row["QTL_ID"], snp, row["CHR"], bp, len(x), f"{1 - nmiss / len(x):.4f}",
                           *(int((x == g).sum()) for g in (0, 1, 2)), nmiss,
                           f"{statistics.median(dps):.1f}" if dps else "NA",
                           f"{sum(v >= 4 for v in dps) / len(dps):.4f}" if dps else "NA",
                           len(dps), depth_status)
        complete = None
        if snp in targets:
            n, status, beta, se, pv = complete_case(prefix, directory, args.kin, args.q_gemma,
                                                    cov, snp, ref, alt, x, y)
            hit = primary.get(snp)
            base = ("SNP_NOT_FOUND", "NA", "NA", "NA")
            if hit:
                base = oriented_result(hit["A1"], hit["A2"], hit["BETA"], hit["SE"], hit["P"], ref, alt)
            complete = (row["QTL_ID"], snp, row["Lead_F_MISS"], row["Miss_Audit_Note"],
                            n, beta, pv, se, status, alt, ref, *base)
        return depth, complete

    with ThreadPoolExecutor(max_workers=min(args.workers, len(t12) or 1)) as pool:
        for depth, complete in pool.map(audit, t12):
            depth_rows.append(depth)
            if complete is not None:
                cc_rows.append(complete)

    for path, rows in ((args.out_depth, depth_rows), (args.out_cc, cc_rows)):
        tmp = Path(path + ".tmp")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        with tmp.open("w", newline="", encoding="utf-8") as fh:
            csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
        tmp.replace(path)
    print(f"[Stage09 depth_audit] audited {len(t12)} Tier 1/2 leads, {len(targets)} Q+K checks.")


if __name__ == "__main__":
    main()
