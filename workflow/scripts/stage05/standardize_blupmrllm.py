#!/usr/bin/env python3
"""Stage 05: Finalize & standardize BLUPmrMLM outputs -> standard 10-col TSV + audit JSON."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


def norm_k(k: str) -> str:
    return str(k).strip().strip("'").strip('"').strip()


def find_files(root: Path):
    inter = [p for p in root.rglob("*") if p.is_file() and "intermediate" in p.name.lower() and p.name.endswith(".csv")]
    final = [p for p in root.rglob("*") if p.is_file() and "final" in p.name.lower() and "result" in p.name.lower() and p.name.endswith(".csv")]
    inter.sort(key=lambda x: x.stat().st_size, reverse=True)
    final.sort(key=lambda x: x.stat().st_mtime, reverse=True)
    return inter, final


def pick_col(keys, *cands, substr=None):
    lower = {norm_k(k).lower(): k for k in keys}
    for c in cands:
        if c.lower() in lower:
            return lower[c.lower()]
    if substr:
        for lk, orig in lower.items():
            if substr.lower() in lk:
                return orig
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--search-root", required=True)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-manht", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()

    inter, final = find_files(Path(args.search_root))
    if not inter or not final:
        raise SystemExit(f"BLUP_FAIL: missing intermediate or final result under {args.search_root}")

    n_sig = 0
    tmp_s = Path(args.out_sig + ".tmp")
    tmp_s.parent.mkdir(parents=True, exist_ok=True)
    with final[0].open(newline="", encoding="utf-8", errors="replace") as f, tmp_s.open("w", encoding="utf-8") as g:
        r = csv.DictReader(f)
        keys = [norm_k(k) for k in (r.fieldnames or [])]
        g.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        c_snp = pick_col(keys, "RS#", "SNP", "MarkerID")
        c_chr = pick_col(keys, "Chromosome", "CHR")
        c_bp = pick_col(keys, "Maker position (bp)", "Marker position (bp)", "Position", "BP", substr="position")
        c_eff = pick_col(keys, "QTN effect", "Effect", substr="effect")
        c_lod = pick_col(keys, "LOD score", "LOD", substr="lod")
        for row in r:
            nr = {norm_k(k): v for k, v in row.items()}
            snp = nr.get(c_snp or "", "").strip()
            bp = nr.get(c_bp or "", "").strip()
            if not snp or not bp:
                continue
            chrom = str(nr.get(c_chr or "", "")).replace("Chr", "").replace("chr", "").strip()
            eff = nr.get(c_eff or "", "NA").strip()
            lod = nr.get(c_lod or "", "NA").strip()
            g.write(f"{snp}\t{chrom}\t{bp}\tNA\tNA\t{eff}\tNA\tNA\t{lod}\tblupmrllm\n")
            n_sig += 1
    tmp_s.replace(args.out_sig)

    n_manht = 0
    tmp_m = Path(args.out_manht + ".tmp")
    with inter[0].open(newline="", encoding="utf-8", errors="replace") as f, tmp_m.open("w", encoding="utf-8") as g:
        r = csv.DictReader(f)
        keys = [norm_k(k) for k in (r.fieldnames or [])]
        g.write("SNP\tCHR\tBP\tP\n")
        c_snp = pick_col(keys, "RS#", "SNP", "MarkerID")
        c_chr = pick_col(keys, "Chromosome", "CHR")
        c_bp = pick_col(keys, "Maker position (bp)", "Marker position (bp)", "Position", "BP", substr="position")
        c_p = pick_col(keys, "pval", "P", "Pvalue", "-log10(P)", substr="log10")
        is_log = bool(c_p and "log10" in c_p.lower())
        for row in r:
            nr = {norm_k(k): v for k, v in row.items()}
            snp, bp, rp = nr.get(c_snp or "", ""), nr.get(c_bp or "", ""), nr.get(c_p or "", "")
            chrom = str(nr.get(c_chr or "", "")).replace("Chr", "").replace("chr", "")
            try:
                x = float(rp)
                pval = 10 ** (-x) if (is_log or x > 1) else x
            except Exception:
                continue
            if snp and bp and math.isfinite(pval) and 0 <= pval <= 1:
                pval = max(pval, 1e-300)
                g.write(f"{snp}\t{chrom}\t{bp}\t{pval:.10e}\n")
                n_manht += 1
    tmp_m.replace(args.out_manht)

    audit = {"model": "blupmrllm", "final_csv": str(final[0]), "inter_csv": str(inter[0]), "n_sig": n_sig, "n_manht": n_manht}
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    print(f"[Stage05 blupmrllm] n_sig={n_sig} n_manht={n_manht}")


if __name__ == "__main__":
    main()
