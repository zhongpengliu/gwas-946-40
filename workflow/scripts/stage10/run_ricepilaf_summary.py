#!/usr/bin/env python3
"""Stage 10: RicePilaf with a private working directory per process and ordered results."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
import math
import os
import re
import sys
import sqlite3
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


def ortholog_rows(nipponbare, references, missing):
    """Supply each Nipponbare gene and the union of its family's other-reference names.

    RicePilaf counts distinct values in a set per gene. A many-to-many join multiplies
    the rows across genomes but adds no names. Keep separate Nipponbare genes separate.
    """
    import pandas as pd

    def pairs(table):
        for group, name in table[["OGI", "Name"]].itertuples(index=False, name=None):
            # An actual null key joins other nulls, separately from a literal placeholder.
            yield None if pd.isna(group) else group, missing if pd.isna(name) else name

    anchors = list(dict.fromkeys(pairs(nipponbare)))
    relatives = {group: set() for group, _ in anchors}
    for reference in references:
        for group, name in pairs(reference):
            if group in relatives and name != missing:
                relatives[group].add(name)
    for group, gene in anchors:
        yield (missing if group is None else group, gene, *relatives[group])


def reference_genes(database, chrom, start, stop):
    """Independently query RicePilaf's read-only GFF database using inclusive overlaps."""
    if not 1 <= start <= stop:
        raise ValueError(f"Invalid RicePilaf coordinates: {chrom}:{start}-{stop}")
    db = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        query = "SELECT id FROM features WHERE seqid=? AND featuretype='gene'"
        if not db.execute(query + " LIMIT 1", (chrom,)).fetchone():
            raise ValueError(f"Missing chromosome in RicePilaf annotation: {chrom}")
        genes = db.execute(query + " AND start<=? AND end>=?", (chrom, stop, start))
        return {row[0] for row in genes}
    finally:
        db.close()


def check_genes(expected, observed, interval):
    seen = set(observed)
    if len(observed) != len(seen) or expected != seen:
        raise ValueError(f"RicePilaf gene mismatch in {interval}: expected {len(expected)}, "
                         f"received {len(observed)}, missing {len(expected - seen)}, extra {len(seen - expected)}")


def interval_summary(interval, args, expected):
    """Retain the four original RicePilaf scores and the native join checks."""
    from callbacks.lift_over.util import get_genes_in_Nb, get_genes_in_other_ref, other_ref_genomes
    from callbacks.summary import util

    nipponbare, genes = get_genes_in_Nb(interval)
    check_genes(expected, nipponbare["Name"].tolist(), interval)
    check_genes(expected, genes, interval)
    others = (get_genes_in_other_ref(ref, interval) for ref in other_ref_genomes if ref != "Nipponbare")
    rows = ortholog_rows(nipponbare, others, util.NULL_PLACEHOLDER)
    lift = util.get_liftover_summary(rows)
    qtl = util.get_qtl_summary(interval)
    literature = util.get_pubmed_summary(interval)
    network = util.get_coexpression_summary(interval, genes, [], args.network, args.algorithm, args.module_size)
    summary = lift.merge(qtl, on="Name", how="left", validate="one_to_one")
    summary = summary.merge(literature, on="Name", how="left", validate="one_to_one")
    summary = summary.merge(network, on="Name", how="right", validate="one_to_one")
    return summary.rename(columns={"Name": "Gene"})


def score_interval(r, *, args, by_dir):
    import pandas as pd
    from callbacks.lift_over.util import get_genomic_intervals_from_input, is_error

    name, qid = r["name"], r["QTL_ID"]
    interval = f"{chrom_to_nb(r['chrom'])}:{r['start']}-{r['end']}"
    out_tsv = by_dir / f"{name}.tsv"
    if is_error(get_genomic_intervals_from_input(interval)):
        raise ValueError(f"Invalid RicePilaf interval {interval}")
    db = Path("static/app_data/annotations/Nb/IRGSPMSU.gff.db")
    expected = reference_genes(db, chrom_to_nb(r["chrom"]), int(r["start"]), int(r["end"]))
    if not expected:
        save_rows(out_tsv, ["Gene", "combined_score"], [])
        return [], [], (name, qid, interval, 0, 0, 0, "NO_REFERENCE_GENES")
    df = interval_summary(interval, args, expected)
    check_genes(expected, df["Gene"].tolist(), interval)
    scores = df.drop(columns=["Gene"]).apply(pd.to_numeric, errors="coerce").fillna(0)
    df["combined_score"] = scores.sum(axis=1)
    if not df["combined_score"].map(math.isfinite).all():
        raise ValueError(f"Nonfinite RicePilaf score in {interval}")
    # Keep exactly N genes. Gene ID gives a reproducible order within an equal score.
    df = df.sort_values(["combined_score", "Gene"], ascending=[False, True])
    with out_tsv.open("x", encoding="utf-8", newline="") as stream:
        df.to_csv(stream, sep="\t", index=False)
    ranked = [(name, qid, interval, rank, gene, value) for rank, (gene, value) in
              enumerate(zip(df["Gene"], df["combined_score"]), 1)]
    ties = []
    for cutoff in sorted({args.top_n, args.evidence_top_n}):
        if len(ranked) > cutoff and ranked[cutoff - 1][-1] == ranked[cutoff][-1]:
            ties += [(*row, cutoff, "Yes" if row[3] <= cutoff else "No")
                     for row in ranked if row[-1] == ranked[cutoff][-1]]
    top = ranked[:args.top_n]
    return top, ties, (name, qid, interval, len(expected), len(ranked), len(top), "SCORED")


def save_rows(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--install-dir", required=True)
    ap.add_argument("--windows-tsv", required=True)
    ap.add_argument("--network", default="OS-CX")
    ap.add_argument("--algorithm", default="clusterone")
    ap.add_argument("--module-size", type=int, default=30)
    ap.add_argument("--top-n", type=int, default=3)
    ap.add_argument("--evidence-top-n", type=int, help="Stage 11 evidence rank cutoff")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    if args.evidence_top_n is None:
        args.evidence_top_n = args.top_n
    if args.workers < 1 or not 1 <= args.evidence_top_n <= args.top_n:
        ap.error("Require positive workers and 1 <= evidence-top-n <= top-n")
    out_dir = Path(args.out_dir).resolve()
    if out_dir.exists() or out_dir.is_symlink():
        raise FileExistsError(f"RicePilaf results already exist: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    with open(args.windows_tsv, newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"name", "QTL_ID", "chrom", "start", "end"} <= set(reader.fieldnames or []):
            raise ValueError("Missing RicePilaf window columns")
        rows = list(reader)
    names = [r["name"] for r in rows]
    if len(set(names)) != len(names) or any(not name or name in (".", "..") or
                                            Path(name).name != name for name in names):
        raise ValueError("Duplicate or invalid RicePilaf window name")
    top, ties, qc = [], [], []
    # Publish only a complete directory. A failed worker leaves no partial input for Stage 11.
    with tempfile.TemporaryDirectory(dir=out_dir.parent) as work:
        result = Path(work)/"result"
        by_dir = result/"by_interval"
        by_dir.mkdir(parents=True)
        if rows:
            workers = min(args.workers, len(rows))
            score = partial(score_interval, args=args, by_dir=by_dir)
            install = Path(args.install_dir).resolve()
            print(f"[Stage10 RicePilaf] {len(rows)} windows, {workers} independent processes")
            with ProcessPoolExecutor(max_workers=workers, initializer=prepare_worker,
                                     initargs=(install, work)) as pool:
                for selected, boundary, audit in pool.map(score, rows):
                    top.extend(selected)
                    ties.extend(boundary)
                    qc.append(audit)
        header = ["name", "QTL_ID", "interval", "rank", "Gene", "combined_score"]
        save_rows(result/"ricepilaf_top_genes.tsv", header, top)
        save_rows(result/"ricepilaf_boundary_ties.tsv", header + ["Cutoff", "Selected"], ties)
        save_rows(result/"ricepilaf_window_qc.tsv",
                  ["name", "QTL_ID", "interval", "Reference_Genes", "Scored_Genes", "Top_Genes", "Status"], qc)
        (result/"ricepilaf.done").write_text(f"RicePilaf finished {len(rows)} windows.\n", encoding="utf-8")
        result.rename(out_dir)
    print(f"[Stage10 RicePilaf] completed {len(rows)} windows, {len(ties)} rows at tied cutoffs.")


if __name__ == "__main__":
    main()
