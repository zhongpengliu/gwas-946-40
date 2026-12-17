#!/usr/bin/env python3
"""Stage 10: Resumable + gc.collect() OOM-safe RicePilaf scoring across 100% of Tier 1/2 windows."""
from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path


def chrom_to_nb(chrom: str) -> str:
    match = re.fullmatch(r"(?:chr)?0*([1-9][0-9]*)(?:\.0+)?", str(chrom), re.I)
    if not match or int(match[1]) > 12:
        raise ValueError(f"Expected a rice nuclear chromosome, got {chrom!r}")
    n = int(match[1])
    return f"Chr{n:02d}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--install-dir", required=True)
    ap.add_argument("--windows-tsv", required=True)
    ap.add_argument("--network", default="OS-CX")
    ap.add_argument("--algorithm", default="clusterone")
    ap.add_argument("--module-size", type=int, default=30)
    ap.add_argument("--top-n", type=int, default=3)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir).resolve()
    by_dir = out_dir / "by_interval"
    out_dir.mkdir(parents=True, exist_ok=True)
    by_dir.mkdir(parents=True, exist_ok=True)
    top_out = out_dir / "ricepilaf_top_genes.tsv"

    rows = []
    with open(args.windows_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(r)

    if not rows:
        tmp = Path(str(top_out) + ".tmp")
        tmp.write_text("name\tQTL_ID\tinterval\trank\tGene\tcombined_score\n", encoding="utf-8")
        tmp.replace(top_out)
        (out_dir / "ricepilaf.done").write_text("RicePilaf 0-window fallback.\n", encoding="utf-8")
        print("[Stage10 RicePilaf] 0 Tier 1/2 windows -> graceful empty deliverables.")
        return

    install = Path(args.install_dir).resolve()
    # RicePilaf caches scores by interval. Never read or write shared static/temp.
    sys.path.insert(0, str(install))
    # Both file_status.db and cached scores live under static/temp. Give the
    # application a fresh working directory with access only to its input data.
    with tempfile.TemporaryDirectory(dir=out_dir) as cache:
        work = Path(cache)
        (work / "static").mkdir()
        (work / "static/app_data").symlink_to(install / "static/app_data", target_is_directory=True)
        if (install / ".env").is_file():
            (work / ".env").symlink_to(install / ".env")
        previous = Path.cwd()
        try:
            os.chdir(work)
            score_intervals(args, rows, out_dir, install)
        finally:
            os.chdir(previous)


def score_intervals(args, rows, out_dir, install):
    import pandas as pd
    from callbacks.lift_over.util import get_genes_in_Nb, get_genomic_intervals_from_input, is_error
    from callbacks.summary.util import make_summary_table

    script_digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    by_dir = out_dir / "by_interval"
    top_out = out_dir / "ricepilaf_top_genes.tsv"
    top_rows = []
    for r in rows:
        name, qid = r["name"], r["QTL_ID"]
        interval = f"{chrom_to_nb(r['chrom'])}:{r['start']}-{r['end']}"
        out_tsv = by_dir / f"{name}.tsv"
        meta = out_tsv.with_suffix(".json")
        cache_key = [interval, args.network, args.algorithm, args.module_size, str(install),
                     script_digest]
        fingerprint = json.dumps(cache_key)
        if (out_tsv.is_file() and out_tsv.stat().st_size > 0 and meta.is_file()
                and meta.read_text(encoding="utf-8") == fingerprint):
            df = pd.read_csv(out_tsv, sep="\t")
        else:
            parsed = get_genomic_intervals_from_input(interval)
            if is_error(parsed):
                raise ValueError(f"Invalid RicePilaf interval {interval}")
            _nb, gids = get_genes_in_Nb(interval)
            df = make_summary_table(interval, gids, [], args.network, args.algorithm, args.module_size).copy()
            scols = [c for c in df.columns if c != "Gene"]
            df["combined_score"] = df[scols].apply(pd.to_numeric, errors="coerce").fillna(0).sum(axis=1)
            df = df.sort_values("combined_score", ascending=False)
            tmp_i = Path(str(out_tsv) + ".tmp")
            df.to_csv(tmp_i, sep="\t", index=False)
            meta.write_text("", encoding="utf-8")
            tmp_i.replace(out_tsv)
            meta.write_text(fingerprint, encoding="utf-8")
            gc.collect()

        for rk, (_, grow) in enumerate(df.head(args.top_n).iterrows(), 1):
            top_rows.append((name, qid, interval, rk, grow.get("Gene", ""), grow.get("combined_score", 0.0)))

    tmp_top = Path(str(top_out) + ".tmp")
    with tmp_top.open("w", encoding="utf-8") as fh:
        fh.write("name\tQTL_ID\tinterval\trank\tGene\tcombined_score\n")
        for tr in top_rows:
            fh.write("\t".join(map(str, tr)) + "\n")
    tmp_top.replace(top_out)
    (out_dir / "ricepilaf.done").write_text(f"RicePilaf finished {len(rows)} windows.\n", encoding="utf-8")
    print(f"[Stage10 RicePilaf] completed {len(rows)} windows.")


if __name__ == "__main__":
    main()
