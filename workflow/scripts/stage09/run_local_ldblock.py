#!/usr/bin/env python3
"""Stage 09: Run container LDBlockShow on Tier 1/2 fine-mapping windows (indexed bcftools slice + uniform SNP thinning + parallel)."""
from __future__ import annotations

import argparse
import csv
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def thin_vcf(in_vcf: Path, out_vcf: Path, max_snps: int) -> int:
    n_var = 0
    with in_vcf.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                n_var += 1
    if n_var == 0:
        return 0
    step = max(1, math.ceil(n_var / max_snps))
    kept = 0
    idx = 0
    with in_vcf.open("r", encoding="utf-8", errors="replace") as fin, out_vcf.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
            else:
                if idx % step == 0 or idx == n_var - 1:
                    fout.write(line)
                    kept += 1
                idx += 1
    return kept


def run_one(r: dict, args, out_dir: Path) -> str:
    wname, qid = r["name"], r["QTL_ID"]
    ch, st, en = r["chrom"], r["start"], r["end"]
    reg = f"Chr{ch}:{st}-{en}"
    pref = out_dir / wname
    raw_vcf = out_dir / f"{wname}.raw.vcf"
    thinned_vcf = out_dir / f"{wname}.thin.vcf"
    reg_vcf = out_dir / f"{wname}.region.vcf"
    pdf = Path(str(pref) + ".pdf")
    if pdf.is_file() and pdf.stat().st_size > 1024:
        return f"{wname}\t{qid}\t{reg}\tOK\t{pdf}\n"
    try:
        subprocess.run(
            ["singularity", "exec", "-B", args.bind, args.sif,
             "bcftools", "view", "-r", reg, args.vcf_gz, "-Ov", "-o", str(raw_vcf)],
            check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=180,
        )
        if raw_vcf.is_file():
            kept = thin_vcf(raw_vcf, thinned_vcf, args.max_snps)
            if kept >= 2:
                subprocess.run(
                    ["singularity", "exec", "-B", args.bind, args.sif,
                     "LDBlockShow", "-InVCF", str(thinned_vcf), "-Region", reg,
                     "-BlockType", "2", "-OutPut", str(pref), "-OutPdf"],
                    check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=300,
                )
    except subprocess.TimeoutExpired:
        pass
    finally:
        for p in (raw_vcf, thinned_vcf, reg_vcf):
            if p.exists():
                try:
                    p.unlink()
                except OSError:
                    pass
    pdf = Path(str(pref) + ".pdf")
    status = "OK" if (pdf.is_file() and pdf.stat().st_size > 0) else "NO_OUTPUT"
    pdf_s = str(pdf) if status == "OK" else "NA"
    return f"{wname}\t{qid}\t{reg}\t{status}\t{pdf_s}\n"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--vcf-gz", required=True)
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--max-plots", type=int, default=20)
    p.add_argument("--max-snps", type=int, default=400)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--out-manifest", required=True)
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(args.windows_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(r)

    target_rows = rows[: args.max_plots]
    names = [row["name"] for row in target_rows]
    if len(set(names)) != len(names) or any(not name or name in (".", "..") or
                                            Path(name).name != name for name in names):
        raise ValueError("Duplicate or invalid LD window name")
    if args.threads < 1:
        p.error("threads must be positive")
    manifest = ["window\tQTL_ID\tregion\tstatus\tpdf_path\n"]
    workers = max(1, min(args.threads, len(target_rows))) if target_rows else 1
    if target_rows:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(lambda r: run_one(r, args, out_dir), target_rows))
        manifest.extend(results)

    tmp = Path(args.out_manifest + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text("".join(manifest), encoding="utf-8")
    tmp.replace(args.out_manifest)
    print(f"[Stage09 LDBlockShow] rendered {len(target_rows)} regions (max_snps={args.max_snps}, threads={workers}).")


if __name__ == "__main__":
    main()
