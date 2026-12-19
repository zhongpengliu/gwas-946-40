#!/usr/bin/env python3
"""Validate Stage 04 raw associations and orient all effects to clean BIM A1."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path
from statistics import NormalDist


STD_HDR = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "STAT", "MODEL"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--model", required=True, choices=["emmax", "emmax_cov", "gemma_lmm", "rmvp_mlm"])
    p.add_argument("--trait", required=True)
    p.add_argument("--raw-file", required=True)
    p.add_argument("--bim", required=True)
    p.add_argument("--qc-json", required=True)
    p.add_argument("--require-se", action="store_true", help="SuSiE input must include standard errors")
    p.add_argument("--gemma-log", help="GEMMA's own .log.txt with trait-specific analyzed counts")
    p.add_argument("--trait-file", help="Stage 02 IID/phenotype pairs for GEMMA count verification")
    p.add_argument("--out-gwas", required=True)
    p.add_argument("--out-sig", required=True)
    p.add_argument("--out-lambda", required=True)
    return p.parse_args()


def coord(chrom, bp):
    chrom = int(re.sub("^chr", "", chrom.strip(), flags=re.I))
    bp = int(bp)
    if not 1 <= chrom <= 12 or bp < 1:
        raise ValueError(f"Invalid rice coordinate {chrom}:{bp}")
    return str(chrom), str(bp)


def read_bim(path):
    variants = {}
    with open(path, encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip():
                continue
            chrom, snp, _, bp, a1, a2 = line.split()
            if snp in variants or snp == ".":
                raise ValueError(f"{path}:{i}: duplicate or missing SNP ID {snp}")
            if a1 == a2 or not {a1, a2} <= {"A", "C", "G", "T"}:
                raise ValueError(f"{path}:{i}: invalid biallelic SNP {snp}")
            variants[snp] = (*coord(chrom, bp), a1, a2)
    return variants


def gemma_inputs(log_path):
    """Read -p, -k and -c from a serial command or the shared part of chromosome commands."""
    lines = Path(log_path).read_text(encoding="utf-8").splitlines()
    labels = ("## Command Line Input =", "## GEMMA null model inputs =")
    commands = [line.split("=", 1)[1].split() for line in lines if line.startswith(labels)]
    if len(commands) != 1:
        raise ValueError(f"{log_path}: expected one GEMMA null model command")
    args = commands[0]
    inputs = []
    for option in ("-p", "-k", "-c"):
        if args.count(option) != 1 or args[-1] == option:
            raise ValueError(f"{log_path}: missing or duplicate GEMMA null model input {option}")
        inputs.append(Path(args[args.index(option) + 1]).resolve())
    return tuple(inputs)


def gemma_null(log_path):
    """Read the two exact variance fields, never pve or the marker-specific REML ratio."""
    lines = Path(log_path).read_text(encoding="utf-8").splitlines()

    def variance(name):
        pattern = re.compile(rf"##\s+{name} estimate in the null model\s*=\s*(.*)")
        try:
            (value,) = [float(m[1]) for line in lines if (m := pattern.fullmatch(line.strip()))]
        except ValueError as exc:
            raise ValueError(f"{log_path}: expected one GEMMA null model {name}") from exc
        if not math.isfinite(value) or value < 0 or (name == "ve" and value == 0):
            raise ValueError(f"{log_path}: invalid GEMMA null model {name}")
        return value

    return variance("vg"), variance("ve")


def gemma_counts(log_path, trait_file, *, chromosome=False):
    """Account for GEMMA's internal per-trait SNP filters before validating output."""
    log = Path(log_path).read_text(encoding="utf-8")

    def count(label):
        matches = re.findall(r"number of " + label + r"\s*=\s*(\d+)", log, flags=re.I)
        if len(matches) != 1:
            raise ValueError(f"{log_path}: expected one GEMMA count for {label}")
        return int(matches[0])

    total = count("total SNPs(?:/var)?")
    tested = count("analyzed SNPs(?:/var)?")
    n = count("analyzed individuals")
    # A single chromosome can be entirely filtered. A whole genome may not be empty.
    if total <= 0 or tested > total or (not chromosome and tested == 0) or n <= 0:
        raise ValueError("GEMMA reported invalid or empty analysis")
    if trait_file:
        samples = {}
        with open(trait_file, encoding="utf-8") as fh:
            for line in fh:
                iid, value = line.split()
                if iid in samples:
                    raise ValueError(f"{trait_file}: duplicate sample {iid}")
                samples[iid] = value != "NA" and math.isfinite(float(value))
        if count("total individuals") != len(samples) or n != sum(samples.values()):
            raise ValueError("GEMMA sample counts disagree with Stage 02 phenotype")
    return total, tested, n


def raw_rows(args):
    """Yield ID, optional coordinate and allele pair, effect, SE, P. Reject format drift."""
    with open(args.raw_file, newline="", encoding="utf-8") as fh:
        if args.model in ("emmax", "emmax_cov"):
            width = None
            for i, line in enumerate(fh, 1):
                if not line.strip():
                    continue
                fields = line.split()
                if len(fields) not in (3, 4) or width not in (None, len(fields)):
                    raise ValueError(f"{args.raw_file}:{i}: expected consistent SNP BETA [SE] P")
                width = len(fields)
                yield fields[0], None, None, fields[1], fields[2] if width == 4 else None, fields[-1]
            return

        gemma = args.model == "gemma_lmm"
        reader = csv.DictReader(fh, delimiter="\t" if gemma else ",")
        names = reader.fieldnames or []
        if len(set(names)) != len(names):
            raise ValueError(f"{args.raw_file}: duplicate raw header")
        if gemma:
            keys = ("rs", "chr", "ps", "allele1", "allele0", "beta", "se", "p_wald")
        else:
            # MVP.Data(fileVCF=...) codes ALT dosage. Its VCF map labels
            # REF/ALT as A1/A2 in some releases (opposite of PLINK A1/A2).
            alt, ref = ("ALT", "REF") if "ALT" in names or "REF" in names else ("A2", "A1")
            pcol = f"{args.trait}.MLM"
            keys = ("SNP", "CHROM" if "CHROM" in names else "CHR", "POS" if "POS" in names else "BP",
                    alt, ref, "Effect", "SE", pcol if pcol in names else "P")
        missing = set(keys) - set(names)
        if missing:
            raise ValueError(f"{args.raw_file}: missing columns {sorted(missing)}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{args.raw_file}:{reader.line_num}: malformed raw record")
            snp, chrom, bp, a1, a2, beta, se, p = (row[k].strip() for k in keys)
            yield snp, coord(chrom, bp), (a1, a2), beta, se, p


def number(raw):
    if raw.upper() in ("NA", ".", ""):
        return math.nan
    return float(raw)


def genomic_inflation(values):
    # Average the middle two chi-square statistics for even n, matching the QQ plot.
    values.sort()
    normal = NormalDist()
    n = len(values)
    bounds = ((n - 1) // 2, n // 2)
    median = sum(normal.inv_cdf(values[i] / 2) ** 2 for i in bounds) / 2
    return median / normal.inv_cdf(0.25) ** 2


def main():
    args = parse_args()
    qc = json.loads(Path(args.qc_json).read_text(encoding="utf-8"))
    bonf_p, sugg_p = float(qc["bonf_p"]), float(qc["sugg_p"])
    expected_m = int(qc["n_snps_M"])
    if not 0 < bonf_p <= sugg_p <= 1 or expected_m <= 0:
        raise ValueError("Invalid Stage 01 thresholds or SNP count")
    expected_tested, n_analyzed = expected_m, None
    if args.gemma_log:
        total, expected_tested, n_analyzed = gemma_counts(args.gemma_log, args.trait_file)
        if args.model != "gemma_lmm" or total != expected_m:
            raise ValueError("GEMMA analysis does not match Stage 01 panel")
    variants = read_bim(args.bim)
    if len(variants) != expected_m:
        raise ValueError("Clean BIM and Stage 01 SNP counts differ")

    outputs = [Path(p) for p in (args.out_gwas, args.out_sig, args.out_lambda)]
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
    temps = [path.with_name(path.name + ".tmp") for path in outputs]
    p_values = []
    top = None
    n_bonf = n_sugg = n_raw = n_no_se = 0
    try:
        with temps[0].open("w", encoding="utf-8") as fg, temps[1].open("w", encoding="utf-8") as fs:
            fg.write("\t".join(STD_HDR) + "\n")
            fs.write("\t".join(STD_HDR + ["TIER"]) + "\n")
            for snp, loc, pair, raw_beta, raw_se, raw_p in raw_rows(args):
                n_raw += 1
                # Pop instead of retaining a second genome-sized set of IDs.
                variant = variants.pop(snp, None)
                if variant is None:
                    raise ValueError(f"{args.raw_file}: unknown or duplicate SNP {snp}")
                chrom, bp, a1, a2 = variant
                if loc is not None and loc != (chrom, bp):
                    raise ValueError(f"{snp}: raw and BIM coordinates differ")
                if pair is not None and pair not in ((a1, a2), (a2, a1)):
                    raise ValueError(f"{snp}: raw and BIM alleles differ")
                # EMMAX on PLINK --recode 12 counts BIM A2. It has no allele columns.
                beta = number(raw_beta) * (1 if pair == (a1, a2) else -1)
                se = number(raw_se) if raw_se is not None else None
                p = number(raw_p)
                if not math.isfinite(beta) or not 0 <= p <= 1:
                    continue
                if args.require_se and (se is None or not 0 < se < math.inf):
                    raise ValueError(f"{args.model} needs a positive finite standard error at {snp} for SuSiE")
                if se is not None and not 0 < se < math.inf:
                    continue
                p = max(p, 1e-300)
                p_values.append(p)
                if top is None or p < top["p"]:
                    top = {"snp": snp, "chr": chrom, "bp": bp, "p": p}
                n_no_se += se is None
                stat = str(beta / se) if se is not None else "NA"
                line = "\t".join((snp, chrom, bp, a1, a2, str(beta), str(se) if se is not None else "NA",
                                  str(p), stat, args.model))
                fg.write(line + "\n")
                if p < sugg_p:
                    tier = "Bonferroni" if p < bonf_p else "Suggestive"
                    n_bonf += p < bonf_p
                    n_sugg += 1
                    fs.write(f"{line}\t{tier}\n")
        if not p_values:
            raise ValueError(f"{args.raw_file}: no usable associations from {n_raw} raw records")
        lam = genomic_inflation(p_values)
        meta = {
            "model": args.model, "trait": args.trait, "expected_M": expected_m,
            "expected_tested_M": expected_tested, "n_analyzed": n_analyzed,
            "count_source": "GEMMA_LOG" if args.gemma_log else "CLEAN_BIM",
            "n_model_filtered": expected_m - expected_tested if args.gemma_log else None,
            "n_raw": n_raw, "n_invalid": n_raw - len(p_values), "n_without_se": n_no_se,
            "n_snps_tested": len(p_values), "snp_count_match": len(p_values) == n_raw == expected_tested,
            "lambda_gc": round(lam, 5), "lambda_ok": 0.85 <= lam <= 1.15,
            "bonf_p": bonf_p, "sugg_p": sugg_p, "n_bonf": n_bonf, "n_sugg_total": n_sugg, "top": top,
        }
        temps[2].write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for temp, path in zip(temps, outputs):
            temp.replace(path)
    finally:
        for temp in temps:
            temp.unlink(missing_ok=True)
    print(f"[Stage04 std] {args.model}.{args.trait}: n={len(p_values)}/{expected_tested} "
          f"invalid={meta['n_invalid']} lambda={lam:.4f} bonf={n_bonf} sugg={n_sugg}")


if __name__ == "__main__":
    main()
