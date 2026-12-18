#!/usr/bin/env python3
"""Stage 10: RicePilaf with a private working directory per process and ordered results."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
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


def prepare_worker(install, cache):
    # RicePilaf uses relative static/temp paths and a SQLite database.
    # Only the immutable inputs are shared. Each process changes its own cwd.
    work = Path(tempfile.mkdtemp(dir=cache))
    (work / "static").mkdir()
    (work / "static/app_data").symlink_to(install / "static/app_data", target_is_directory=True)
    if (install / ".env").is_file():
        (work / ".env").symlink_to(install / ".env")
    sys.path.insert(0, str(install))
    os.chdir(work)


def score_interval(r, *, args, by_dir, install, script_digest):
    import pandas as pd
    from callbacks.lift_over.util import get_genes_in_Nb, get_genomic_intervals_from_input, is_error
    from callbacks.summary.util import make_summary_table

    top_rows = []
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
    return top_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--install-dir", required=True)
    ap.add_argument("--windows-tsv", required=True)
    ap.add_argument("--network", default="OS-CX")
    ap.add_argument("--algorithm", default="clusterone")
    ap.add_argument("--module-size", type=int, default=30)
    ap.add_argument("--top-n", type=int, default=3)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    if args.workers < 1:
        ap.error("workers must be positive")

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

    names = [r["name"] for r in rows]
    if len(set(names)) != len(names) or any(not name or name in (".", "..") or
                                            Path(name).name != name for name in names):
        raise ValueError("Duplicate or invalid RicePilaf window name")
    install = Path(args.install_dir).resolve()
    script_digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    score = partial(score_interval, args=args, by_dir=by_dir, install=install, script_digest=script_digest)
    workers = min(args.workers, len(rows))
    print(f"[Stage10 RicePilaf] {len(rows)} windows, {workers} independent processes")
    with tempfile.TemporaryDirectory(dir=out_dir) as cache:
        with ProcessPoolExecutor(max_workers=workers, initializer=prepare_worker,
                                 initargs=(install, cache)) as pool:
            top_rows = [row for group in pool.map(score, rows) for row in group]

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
