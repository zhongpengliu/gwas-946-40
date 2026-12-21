#!/usr/bin/env python3
"""Align external, pre-curated phenotypes. Neither BLUP nor H² is re-fit here."""
from __future__ import annotations

import argparse
import sys
import csv
from concurrent.futures import ThreadPoolExecutor
import json
import math
import re
import shutil
import statistics
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.models import MAGMA_MIN_N
from workflow.scripts.stage02.phenotype_review import review


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--traits-table", required=True)
    p.add_argument("--heritability-table")
    p.add_argument("--clean-fam", required=True)
    p.add_argument("--traits-csv", required=True)
    p.add_argument("--qei-only-csv", default="")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")
    return args


def validate_traits(traits):
    """The same name must survive TSV, R, and model output filenames."""
    if not traits or len(set(traits)) != len(traits):
        raise ValueError("Missing or duplicate trait names")
    reserved = {"TAXA", "NA", "NAN", "INF", "INFINITY", "TRUE", "FALSE", "NULL"}
    # rMVP runs R make.names() when it imports phenotypes. These names gain a dot.
    r_keywords = {"if", "else", "repeat", "while", "function", "for", "in", "next", "break",
                  "NA_integer_", "NA_real_", "NA_complex_", "NA_character_"}
    for name in traits:
        if len(name) > 100:
            raise ValueError("Use at most 100 characters per trait name for model output filenames")
        # Match Snakemake's suffix check before any cluster work is submitted.
        if re.search(r"(.+)\1{19,}$", name):
            raise ValueError(f"Rename {name!r}: Snakemake rejects periodic suffixes repeated 20 or more times")
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name.upper() in reserved or name in r_keywords:
            raise ValueError(f"Invalid trait name {name!r}. Use a letter followed by letters, digits or _ "
                             "and avoid Taxa and R reserved names such as NA, TRUE, if or NA_real_.")


def number(value, context):
    text = value.strip()
    if text.upper() in ("", "NA", "NAN", "NULL", "."):
        return None
    try:
        v = float(text)
    except ValueError as exc:
        raise SystemExit(f"Invalid number for {context}: {text!r}") from exc
    if not math.isfinite(v):
        raise SystemExit(f"Nonfinite number for {context}: {text!r}")
    return v


def trait_values(rows, taxa, trait, discovery=True):
    """Validate only the analysis samples. Other IDs cannot supply missing observations."""
    values = [number(rows[s][trait], f"{s} {trait}") for s in taxa]
    observed = [v for v in values if v is not None]
    if len(set(observed)) < 2:
        raise ValueError(f"Missing or constant trait: {trait}")
    if discovery and len(observed) < MAGMA_MIN_N:
        raise ValueError(f"{trait}: {len(observed)} observed, MAGMA --pval requires at least {MAGMA_MIN_N}")
    return values, observed


def excluded_observed(rows, taxa, trait):
    return sum(number(rows[s][trait], f"{s} {trait}") is not None for s in rows.keys() - set(taxa))


def read_unique(path, delimiter, key, required):
    records = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh, delimiter=delimiter)
        hdr = rd.fieldnames or []
        if not hdr or any(not c.strip() for c in hdr) or len(set(hdr)) != len(hdr):
            raise SystemExit(f"Empty or duplicate header in {path}")
        samples = key is None
        key = key or hdr[0]
        missing = {key, *required} - set(hdr)
        if missing:
            raise SystemExit(f"Missing columns in {path}: {sorted(missing)}")
        for row in rd:
            sid = (row[key] or "").strip()
            if samples and sid == "NA":
                raise ValueError(f"Ambiguous sample ID NA in {path} line {rd.line_num}")
            if not sid or sid in records or None in row or None in row.values():
                raise SystemExit(f"Malformed, empty or duplicate record in {path} line {rd.line_num}: {sid!r}")
            records[sid] = row
    return records


def read_heritability(path, traits):
    rows = read_unique(path, ",", "output_col", ("H2",)) if path else {}
    if path and not set(rows).intersection(traits):
        raise SystemExit("No output_col in the heritability table matches the selected traits")
    values = {}
    for trait, row in rows.items():
        h2 = number(row["H2"], f"{trait} H2")
        if h2 is not None and not 0 <= h2 <= 1:
            raise SystemExit(f"H2 outside [0,1] for {trait}: {h2}")
        if row.get("source_type", "").strip() not in ("", "BLUP", "zBLUP", "SingleEnv", "External"):
            raise SystemExit(f"Unknown source_type for {trait}")
        values[trait] = h2
    return rows, values


def trait_audit(trait, n_valid, row, h2, qei):
    source = row.get("source_type", "").strip()
    if not source:
        if trait.endswith("BLUP"):
            source = "zBLUP" if trait.endswith("_zBLUP") else "BLUP"
        else:
            source = "External" if h2 is not None else "SingleEnv"
    info = {"source_type": source, "n_valid": n_valid, "scope": "QEI_ONLY" if qei else "GWAS"}
    if source not in ("BLUP", "zBLUP") or qei:
        info["H2_status"] = "EXTERNAL_UNVERIFIED" if h2 is not None else "SINGLE_ENV_NA"
        return info

    # These are upstream diagnostics, potentially from a larger pre-QC panel.
    # Never infer convergence or repeat coverage for legacy H² tables.
    for key in ("n_envs", "n_taxa_obs", "n_taxa_repeated", "repeat_fraction", "min_pair_n",
                "min_repeat_fraction", "harmonic_mean_envs", "mean_pairwise_r"):
        info[key] = number(row.get(key, ""), f"{trait} {key}")
    for key in ("fit_converged", "singular_fit", "overlap_ok"):
        text = row.get(key, "").strip().upper()
        if text not in ("TRUE", "FALSE", "", "NA"):
            raise SystemExit(f"Invalid {trait} {key}: {text!r}")
        info[key] = {"TRUE": True, "FALSE": False}.get(text)
    info["recommend_level"] = row.get("recommend_level", "")
    n_obs, n_rep = info["n_taxa_obs"], info["n_taxa_repeated"]
    if any(v is not None and (v < 0 or not v.is_integer()) for v in (n_obs, n_rep, info["n_envs"])):
        raise SystemExit(f"Invalid sample or environment counts for {trait}")
    if n_obs is not None and n_rep is not None and n_rep > n_obs:
        raise SystemExit(f"Repeated sample count exceeds observed count for {trait}")
    fraction = info["repeat_fraction"]
    if fraction is not None and not 0 <= fraction <= 1:
        raise SystemExit(f"Invalid repeat fraction for {trait}")
    if h2 is None:
        status = "MISSING_BLUP_H2"
    elif ((n_obs is not None and n_obs < n_valid) or (n_rep is not None and n_rep == 0) or
          (info["n_envs"] is not None and info["n_envs"] < 2) or
          info["fit_converged"] is False or info["singular_fit"] is True or
          info["overlap_ok"] is False or info["recommend_level"] not in ("", "Core_HighStability")):
        status = "EXTERNAL_REVIEW"
    elif any(info[k] is None for k in ("fit_converged", "singular_fit", "overlap_ok",
                                        "n_taxa_obs", "n_taxa_repeated", "repeat_fraction")):
        status = "LEGACY_UNVERIFIED"
    else:
        status = "EXTERNAL_QC_REPORTED"
    info["H2_status"] = status
    return info


def main():
    args = parse_args()
    traits = [t.strip() for t in args.traits_csv.split(",")]
    qei = [t.strip() for t in args.qei_only_csv.split(",")] if args.qei_only_csv else []
    exported = traits + qei
    try:
        validate_traits(exported)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    taxa = []
    with open(args.clean_fam, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) < 2:
                raise SystemExit(f"Invalid FAM record: {line!r}")
            taxa.append(parts[1])
    if "NA" in taxa:
        raise SystemExit("Ambiguous sample ID NA in FAM")
    if not taxa or len(set(taxa)) != len(taxa):
        raise SystemExit("Missing or duplicate sample ID in FAM")

    rows = read_unique(args.traits_table, "\t", None, exported)
    absent = set(taxa) - rows.keys()
    if absent:
        raise SystemExit(f"{len(absent)} FAM samples absent from traits table: {sorted(absent)[:5]}")
    herit, h2_map = read_heritability(args.heritability_table, traits)

    # Validate the post-QC subset before replacing any outputs.
    values = {}
    details = {}
    stats = ["phenotype\tn_non_missing\tn_missing\tmean\tsd\tmin\tmax\n"]
    workers = min(args.workers, len(exported))

    def summarize(t):
        try:
            vals, obs = trait_values(rows, taxa, t, discovery=t in traits)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        # Round-trip precision is needed for closely spaced BLUP estimates.
        column = ["NA" if v is None else repr(v) for v in vals]
        summary = (f"{t}\t{len(obs)}\t{len(vals)-len(obs)}\t{statistics.mean(obs)}\t"
                     f"{statistics.stdev(obs)}\t{min(obs)}\t{max(obs)}\n")
        detail = trait_audit(t, len(obs), herit.get(t, {}), h2_map.get(t), t in qei)

        detail["var_y"] = statistics.variance(obs)
        detail["n_zero"] = obs.count(0.0)
        detail["excluded_observed"] = excluded_observed(rows, taxa, t)
        return t, column, summary, detail

    # Preserve input column order even when the individual tasks finish out of order.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for t, column, summary, detail in pool.map(summarize, exported):
            values[t] = column
            stats.append(summary)
            details[t] = detail
            print(f"{t} n_valid={detail['n_valid']} excluded_observed={detail['excluded_observed']}")

    audit = {
        "input_rows": len(rows),
        "excluded_rows": len(rows) - len(taxa),
        "n_samples": len(taxa),
        "n_traits": len(traits),
        "qei_only_traits": qei,
        "heritability_H2": "External_pre_QC_estimates" if args.heritability_table else "NOT_SUPPLIED",
        "heritability_by_trait": {t: h2_map.get(t) for t in traits},
        "phenotype_qc_by_trait": details,
        "shift_audit_status": "NOT_TESTED",
    }

    out = Path(args.out_dir)
    by_trait = out / "traits_by_name"
    by_trait.mkdir(parents=True, exist_ok=True)
    numeric = {t:[float(x) if x != "NA" else None for x in col] for t,col in values.items()}
    for t,counts in review(out,taxa,numeric,workers).items():
        details[t].update(counts)
    audit["review_scope"] = "SELECTED_COLUMNS_PANEL_ONLY"

    def write(dest, lines):
        tmp = Path(str(dest) + ".tmp")
        with tmp.open("w", encoding="utf-8") as fh:
            fh.writelines(lines)
        tmp.replace(dest)

    h_dst = out / "traits_rep.varcor_Heritability.txt"
    tmp_h = Path(str(h_dst) + ".tmp")
    if args.heritability_table:
        shutil.copyfile(args.heritability_table, tmp_h)
    else:
        tmp_h.write_text("output_col,H2\n", encoding="utf-8")
    tmp_h.replace(h_dst)
    matrix = ["\t".join(["Taxa", *exported]) + "\n"]
    for i, sid in enumerate(taxa):
        matrix.append("\t".join([sid, *(values[t][i] for t in exported)]) + "\n")
    write(out / "traits.clean.tsv", matrix)

    def export(t):
        write(by_trait / f"trait.{t}.txt", (f"{s}\t{v}\n" for s, v in zip(taxa, values[t])))
        # GEMMA treats -9 in FAM column 6 as missing. The -p file keeps it as a measurement.
        if t in traits:
            write(by_trait / f"gemma.{t}.txt", (v + "\n" for v in values[t]))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(export, exported))
    write(out / "traits_check.stats-pvalue.txt", stats)
    write(out / "PHENOTYPE_SHIFT_WARNING.txt", [
        "NOT_TESTED: Stage 02 consumes pre-curated phenotypes and cannot test raw environment offsets.\n"
    ])
    write(out / "phenotype_audit.json", [json.dumps(audit, indent=2, ensure_ascii=False, allow_nan=False) + "\n"])
    print(f"[Stage02 align] {len(taxa)} samples, {len(traits)} GWAS and {len(qei)} additional QEI traits.")


if __name__ == "__main__":
    main()
