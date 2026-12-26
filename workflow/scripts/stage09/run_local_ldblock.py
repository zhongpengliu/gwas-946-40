#!/usr/bin/env python3
"""Stage 09: Run container LDBlockShow on Tier 1/2 fine-mapping windows (indexed bcftools slice + uniform SNP thinning + parallel)."""
from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.genome_meta import vcf_chrom

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from ld_plot import render
else:
    from ..ld_plot import render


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
    reg = f"{vcf_chrom(getattr(args, 'cfg', {}), ch)}:{st}-{en}"
    pref = out_dir / wname
    if Path(f"{pref}.pdf").exists():
        raise FileExistsError(f"LD plot already exists: {pref}")
    command = [args.container, "exec", "-B", args.bind, args.sif]
    with tempfile.TemporaryDirectory(dir=out_dir) as work:
        raw = Path(work) / "raw.vcf"
        thinned = Path(work) / "thin.vcf"
        subprocess.run([*command, "bcftools", "view", "-r", reg, args.vcf_gz, "-Ov", "-o", str(raw)],
                       check=True, timeout=180)
        if thin_vcf(raw, thinned, args.max_snps) < 2:
            return f"{wname}\t{qid}\t{reg}\tINSUFFICIENT_SNPS\tNA\n"
        pdf = render([*command, "LDBlockShow"], thinned, reg, pref, timeout=300)
    return f"{wname}\t{qid}\t{reg}\tOK\t{pdf}\n"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", type=Path)
    p.add_argument("--windows-tsv", required=True)
    p.add_argument("--vcf-gz", required=True)
    p.add_argument("--sif", required=True)
    p.add_argument("--bind", default="/public")
    p.add_argument("--container", choices=("singularity","apptainer"), default="singularity")
    p.add_argument("--max-plots", type=int, default=20)
    p.add_argument("--max-snps", type=int, default=400)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--out-manifest", required=True)
    args = p.parse_args()
    args.cfg = yaml.safe_load(args.config.read_text()) if args.config else {}

    out_dir = Path(args.out_dir)
    if Path(args.out_manifest).exists() or (out_dir.is_dir() and any(out_dir.iterdir())):
        raise FileExistsError(f"LD outputs already exist: {out_dir}")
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
    with tmp.open("x", encoding="utf-8") as fh:
        fh.writelines(manifest)
    tmp.replace(args.out_manifest)
    rendered = sum("\tOK\t" in row for row in manifest[1:])
    print(f"[Stage09 LDBlockShow] rendered {rendered}/{len(target_rows)} regions (max_snps={args.max_snps}, threads={workers}).")


if __name__ == "__main__":
    main()
