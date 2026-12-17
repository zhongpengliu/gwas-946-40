#!/usr/bin/env python3
"""Stage 01: Selfing-crop variant QC from PLINK --freqx and --missing.
Enforces: O(HET) <= max_ohet, N_Hom_Minor >= min_hom_minor, Inbreeding F >= min_f.
Writes keep_variants.snplist, variant_qc_stats.tsv (including exact F_MISS), and F-distribution audit.
"""
from __future__ import annotations

import argparse
from itertools import zip_longest
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--frqx", required=True)
    p.add_argument("--lmiss", required=True)
    p.add_argument("--max-ohet", type=float, default=0.20)
    p.add_argument("--min-hom-minor", type=int, default=3)
    p.add_argument("--min-f", type=float, default=0.20)
    p.add_argument("--out-snplist", required=True)
    p.add_argument("--out-stats", required=True)
    p.add_argument("--out-fdist", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    bins = {"<0": 0, "[0,0.2)": 0, "[0.2,0.5)": 0, "[0.5,0.8)": 0, "[0.8,1.0]": 0}
    n_total = 0
    n_pass = 0
    fail_ohet = fail_hom = fail_f = 0

    tmp_snp = Path(args.out_snplist + ".tmp")
    tmp_st = Path(args.out_stats + ".tmp")

    with open(args.frqx, encoding="utf-8") as fh, \
         open(args.lmiss, encoding="utf-8") as missing, \
         tmp_snp.open("w", encoding="utf-8") as fsnp, \
         tmp_st.open("w", encoding="utf-8") as fst:
        if (fh.readline().split()[:4] != ["CHR", "SNP", "A1", "A2"]
                or missing.readline().split() != ["CHR", "SNP", "N_MISS", "N_GENO", "F_MISS"]):
            raise ValueError("Unexpected PLINK --freqx or --missing header")
        fst.write("SNP\tCHR\tA1\tA2\tN_HOM_A1\tN_HET\tN_HOM_A2\tN_HOM_MINOR\tMAF\tF_MISS\tO_HET\tH_EXP\tF_INBRED\tSTATUS\n")
        # Both files come from the same autosomal founder panel in BIM order.
        # Stream them together, checking the call counts before computing F_MISS.
        for line, miss_line in zip_longest(fh, missing, fillvalue=""):
            parts, miss = line.split(), miss_line.split()
            if len(parts) != 10 or len(miss) != 5 or parts[:2] != miss[:2]:
                raise ValueError(f"Inconsistent PLINK reports at variant {n_total + 1}")
            n_total += 1
            chrom, snp, a1, a2 = parts[:4]
            h1, het, h2 = map(int, parts[4:7])
            n_nm = h1 + het + h2
            n_miss, n_geno = map(int, miss[2:4])
            if (min(h1, het, h2, n_miss) < 0 or n_nm == 0 or n_nm + n_miss != n_geno
                    or int(parts[9]) != n_miss):
                raise ValueError(f"Inconsistent PLINK genotype counts at {snp}")
            f_miss = n_miss / n_geno
            p_a1 = (2.0 * h1 + het) / (2.0 * n_nm)
            maf = min(p_a1, 1.0 - p_a1)
            o_het = het / float(n_nm)
            h_exp = 2.0 * p_a1 * (1.0 - p_a1)
            f_val = 1.0 - (o_het / h_exp) if h_exp > 0 else 1.0
            n_hom_minor = min(h1, h2)

            if f_val < 0:
                bins["<0"] += 1
            elif f_val < 0.2:
                bins["[0,0.2)"] += 1
            elif f_val < 0.5:
                bins["[0.2,0.5)"] += 1
            elif f_val < 0.8:
                bins["[0.5,0.8)"] += 1
            else:
                bins["[0.8,1.0]"] += 1

            reasons = []
            if o_het > args.max_ohet:
                reasons.append("FAIL_OHET")
                fail_ohet += 1
            if n_hom_minor < args.min_hom_minor:
                reasons.append("FAIL_HOM_MINOR")
                fail_hom += 1
            if f_val < args.min_f:
                reasons.append("FAIL_F")
                fail_f += 1

            status = "PASS" if not reasons else ",".join(reasons)
            if not reasons:
                n_pass += 1
                fsnp.write(f"{snp}\n")
                fst.write(
                    f"{snp}\t{chrom}\t{a1}\t{a2}\t{h1}\t{het}\t{h2}\t{n_hom_minor}\t"
                    f"{maf:.5f}\t{f_miss:.5f}\t{o_het:.5f}\t{h_exp:.5f}\t{f_val:.5f}\t{status}\n"
                )

    if not n_pass:
        raise ValueError("No markers passed variant QC")
    tmp_snp.replace(args.out_snplist)
    tmp_st.replace(args.out_stats)

    tmp_fd = Path(args.out_fdist + ".tmp")
    with tmp_fd.open("w", encoding="utf-8") as fd:
        fd.write("Metric\tValue\n")
        fd.write(f"input_after_geno_maf\t{n_total}\n")
        fd.write(f"pass_all_selfing_qc\t{n_pass}\n")
        fd.write(f"fail_ohet\t{fail_ohet}\n")
        fd.write(f"fail_hom_minor\t{fail_hom}\n")
        fd.write(f"fail_inbreeding_f\t{fail_f}\n")
        for b, cnt in bins.items():
            fd.write(f"bin_F_{b}\t{cnt}\n")
    tmp_fd.replace(args.out_fdist)
    print(f"[Stage01 selfing_qc] in={n_total} pass={n_pass} fail_ohet={fail_ohet} fail_hom={fail_hom} fail_F={fail_f}")


if __name__ == "__main__":
    main()
