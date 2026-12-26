#!/usr/bin/env python3
"""Validate GMAT annotated AA pairs and adjust across the original panel."""
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.models import remmax_hub_warning


def position(chrom, bp):
    key = chrom.lower()
    coord = (int(key[3:] if key.startswith("chr") else key), int(bp))
    if not 1 <= coord[0] <= 12 or coord[1] < 1:
        raise ValueError(f"invalid marker position {coord}")
    return coord


def read_panel(path):
    panel = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            chrom, snp, _, bp, _, _ = line.split()
            if snp in panel:
                raise ValueError(f"duplicate marker in panel: {snp}")
            panel[snp] = position(chrom, bp)
    if len(panel) < 2:
        raise ValueError("fewer than two markers in REMMAX panel")
    return panel


def read_pairs(path, panel):
    pairs = []
    seen = set()
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().lower().split()
        if len(header) != len(set(header)):
            raise ValueError(f"ambiguous annotated REMMAX header in {path}")

        def field(*names, optional=False):
            for name in names:
                if name in header:
                    return header.index(name)
            if not optional:
                raise ValueError(f"missing {names[0]} in annotated REMMAX file {path}")

        # GMAT's snp_0/snp_1 columns are array indices. p_app is the screening P.
        marker_cols = [(field(f"snp{i}_id", f"snp{i+1}"),
                        field(f"snp{i}_chr", f"chr{i+1}"),
                        field(f"snp{i}_bp", f"bp{i+1}")) for i in (0, 1)]
        p_col = field("p", "pvalue", "p_value")
        eff = field("eff", "effect", optional=True)
        chi = field("chi", "chi2", optional=True)
        for lineno, line in enumerate(fh, 2):
            row = line.split()
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"{path}:{lineno} truncated REMMAX row")
            pv = float(row[p_col])
            if not 0 <= pv <= 1:
                raise ValueError(f"{path}:{lineno} invalid P")
            record = {"P": pv, "EFF": row[eff] if eff is not None else "NA",
                      "CHI": row[chi] if chi is not None else "NA"}
            for j, (idx, c, b) in enumerate(marker_cols, 1):
                snp = row[idx]
                coord = position(row[c], row[b])
                if panel.get(snp) != coord:
                    raise ValueError(f"{path}:{lineno} unmatched marker {snp}")
                record[f"SNP{j}"] = snp
                record[f"CHR{j}"], record[f"BP{j}"] = coord
            key = frozenset((record["SNP1"], record["SNP2"]))
            if len(key) != 2 or key in seen:
                raise ValueError(f"{path}:{lineno} self or duplicate AA pair")
            seen.add(key)
            pairs.append(record)
    return pairs


def variance_fit(log):
    """GMAT returns the last variance estimates even when it does not converge."""
    verdicts = {"Variances converged.": "CONVERGED", "Variances not converged.": "NOT_CONVERGED"}
    found = []
    with log.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            message = line.strip().removeprefix("INFO:root:").strip()
            if message in verdicts:
                found.append(verdicts[message])
    return found[0] if len(found) == 1 else "UNVERIFIED"


def main():
    p = argparse.ArgumentParser()
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--raw-dir", type=Path)
    source.add_argument("--annotated", type=Path)
    p.add_argument("--raw-approx", type=Path, help="Optional raw GMAT approximate screening output (epiAA)")
    p.add_argument("--bim-30k", type=Path, required=True)
    p.add_argument("--fit-log", type=Path, required=True, help="This trait's GMAT fit log")
    p.add_argument("--pheno", type=Path)
    p.add_argument("--fdr-alpha", type=float, default=0.05)
    p.add_argument("--exploratory-p", type=float, default=1.0e-8)
    p.add_argument("--out-tsv", required=True)
    p.add_argument("--out-audit", required=True)
    args = p.parse_args()
    if not 0 < args.fdr_alpha <= 1 or not 0 < args.exploratory_p <= 1:
        p.error("invalid significance threshold")
    if args.raw_dir:
        annotated = list(args.raw_dir.glob("epiAA*.anno"))
        if len(annotated) != 1:
            p.error(f"expected one annotated REMMAX file, found {annotated}")
        args.annotated = annotated[0]
        if args.raw_approx is None:
            cand = args.annotated.with_suffix("")
            if cand.is_file():
                args.raw_approx = cand
    elif args.raw_approx is None and args.annotated.suffix == ".anno":
        cand = args.annotated.with_suffix("")
        if cand.is_file():
            args.raw_approx = cand

    n_approx_screened = None
    if args.raw_approx is not None and args.raw_approx.is_file():
        with args.raw_approx.open("rb") as fh:
            n_lines = sum(1 for _ in fh)
        n_approx_screened = max(0, n_lines - 1)

    panel = read_panel(args.bim_30k)
    n_snps = len(panel)
    m_pair = n_snps * (n_snps - 1) // 2
    bonf_pair = 0.05 / m_pair
    pairs = read_pairs(args.annotated, panel)
    fit = variance_fit(args.fit_log)
    usable = fit == "CONVERGED"
    # Conservative upper bounds: unreported pairs are assigned P=1.
    pairs.sort(key=lambda x: x["P"])
    bh_vals = [min(1.0, rec["P"] * (m_pair / (idx + 1))) for idx, rec in enumerate(pairs)]
    for i in range(len(bh_vals) - 2, -1, -1):
        bh_vals[i] = min(bh_vals[i], bh_vals[i + 1])

    out = Path(args.out_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    n_bonf = n_fdr = n_exp = 0
    bh_snp_counts = Counter()
    with tmp.open("w", encoding="utf-8") as fh:
        fh.write("SNP1\tCHR1\tBP1\tSNP2\tCHR2\tBP2\tEFF\tCHI\tP\tBH_FDR_FullSet\tSIG_BONF\tSIG_BH_FDR\tEXPLORATORY_1E8\tVARIANCE_FIT\n")
        for rec, fdr in zip(pairs, bh_vals):
            # Keep the diagnostics. Only a converged fit can support significance calls.
            s_bonf = s_fdr = s_exp = "NA"
            if usable:
                s_bonf = "Yes" if rec["P"] < bonf_pair else "No"
                s_fdr = "Yes" if fdr < args.fdr_alpha else "No"
                s_exp = "Yes" if rec["P"] < args.exploratory_p else "No"
                n_bonf += s_bonf == "Yes"
                if s_fdr == "Yes":
                    n_fdr += 1
                    bh_snp_counts[rec["SNP1"]] += 1
                    bh_snp_counts[rec["SNP2"]] += 1
                n_exp += s_exp == "Yes"
            fh.write(f"{rec['SNP1']}\t{rec['CHR1']}\t{rec['BP1']}\t{rec['SNP2']}\t{rec['CHR2']}\t{rec['BP2']}\t"
                     f"{rec['EFF']}\t{rec['CHI']}\t{rec['P']:.17g}\t{fdr:.17g}\t{s_bonf}\t{s_fdr}\t{s_exp}\t{fit}\n")
    tmp.replace(out)

    top_hub_snp = None
    top_hub_pairs = 0
    top_hub_share = 0.0
    if usable and n_fdr > 0 and bh_snp_counts:
        top_hub_snp, top_hub_pairs = min(bh_snp_counts.items(), key=lambda kv: (-kv[1], kv[0]))
        top_hub_share = round(top_hub_pairs / n_fdr, 4)
    hub_warning = bool(usable and remmax_hub_warning(n_fdr, top_hub_share))

    audit = {
        "model": "remmax_aa",
        "source_file": str(args.annotated),
        "raw_approx_file": str(args.raw_approx) if args.raw_approx is not None and args.raw_approx.is_file() else None,
        "variance_fit": fit,
        "status": ("OK" if pairs else "NO_REPORTED_PAIRS") if usable else fit,
        "n_observed": len(args.pheno.read_text().splitlines()) if args.pheno else None,
        "bh_method": "upper bound with unreported pairs assigned P=1; exploratory under hub/LD dependence",
        "n_snps_30k": n_snps,
        "M_pairs": m_pair,
        "bonf_p_fullset": bonf_pair,
        "fdr_alpha": args.fdr_alpha,
        "exploratory_p": args.exploratory_p,
        "n_approx_screened_pairs": n_approx_screened,
        "n_exact_lt_pcut_pairs": len(pairs),
        "n_prefiltered_pairs": len(pairs),
        "n_sig_bonf": n_bonf if usable else None,
        "n_sig_bh_fdr": n_fdr if usable else None,
        "n_exploratory_1e8": n_exp if usable else None,
        "top_hub_snp": top_hub_snp,
        "top_hub_snp_pairs": top_hub_pairs,
        "top_hub_snp_share": top_hub_share,
        "hub_inflation_warning": hub_warning,
    }
    tmp_a = Path(args.out_audit + ".tmp")
    tmp_a.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    tmp_a.replace(args.out_audit)
    if usable:
        print(f"[Stage06 REMMAX] {fit} M_pair={m_pair:,} bonf={n_bonf} fdr={n_fdr} exp1e-8={n_exp}")
    else:
        print(f"[Stage06 REMMAX WARN] {fit}. Retained {len(pairs)} diagnostic pairs. No interaction calls.")


if __name__ == "__main__":
    main()
