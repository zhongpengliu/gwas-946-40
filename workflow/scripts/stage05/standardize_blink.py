#!/usr/bin/env python3
"""Read one fresh trait-specific GAPIT BLINK output. Always use the BIM denominator."""
import argparse
import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.gapit import hd_threshold
from stage05_io import check_panel, column, coordinate, invariant_markers, marker_columns, number, write_audit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--bim", required=True)
    parser.add_argument("--qc-json", type=Path, required=True)
    parser.add_argument("--out-sig", required=True)
    parser.add_argument("--out-manht", required=True)
    parser.add_argument("--out-audit", required=True)
    args = parser.parse_args()
    # Match the association table structure, without filtering words inside the trait.
    result = re.compile(r"GAPIT\.Association\.GWAS[._]Results\.BLINK\."
                        + re.escape(args.trait) + r"(?:\(.*)?\.csv")
    files = sorted(p for p in args.raw.glob("*.csv") if result.fullmatch(p.name))
    # 仅使用本性状的 Kansas，缺失或有其他来源时停止，不回退到 NYC。
    stem = f"GAPIT.Association.GWAS_Results.BLINK.{args.trait}"
    raw = args.raw / f"{stem}(Kansas).csv"
    alternate = args.raw / f"{stem}(NYC).csv"
    primary = args.raw / f"BLINK.Kansas.{args.trait}.csv"
    if primary.is_file():
        if files:
            raise ValueError(f"Mixed BLINK result sources for {args.trait}")
        raw = primary
    elif files not in ([raw], [raw, alternate]):
        raise ValueError(f"Expected Kansas with optional NYC for {args.trait}, found {files}")
    positions = {}
    scores = []
    with raw.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader, [])
        sid, ch, bp = marker_columns(header)
        p = column(header, "P.value", "P", "pval")
        beta = column(header, "Effect", "BETA", required=False)
        for row in reader:
            if not row:
                continue
            marker = row[sid].strip()
            if not marker or marker in positions:
                raise ValueError(f"Missing or duplicate BLINK marker: {marker!r}")
            positions[marker] = coordinate(row[ch], row[bp])
            pv = number(row[p], optional=True)
            if pv is None:
                continue
            if not 0 <= pv <= 1:
                raise ValueError(f"Invalid BLINK P on line {reader.line_num}: {pv}")
            scores.append((marker, row[beta] if beta is not None else "NA", max(pv, 1e-300)))

    excluded = invariant_markers(args.raw)
    if not excluded.keys().isdisjoint(positions):
        raise ValueError("BLINK reported a marker excluded before imputation")
    n_panel, refs = check_panel(args.bim, {**positions, **excluded})
    qc = json.loads(args.qc_json.read_text(encoding="utf-8"))
    if raw == primary and n_panel != len(positions) + len(excluded):
        raise ValueError("Incomplete primary BLINK result")
    if not scores or n_panel != qc["panel_hd_snps"]:
        raise ValueError("Empty BLINK output or panel size inconsistent with Stage 01")
    threshold = hd_threshold(qc)
    tmp_s, tmp_m = Path(args.out_sig + ".tmp"), Path(args.out_manht + ".tmp")
    tmp_s.parent.mkdir(parents=True, exist_ok=True)
    n_sig = 0
    with tmp_s.open("w", encoding="utf-8") as sig, tmp_m.open("w", encoding="utf-8") as manht:
        for fh in (sig, manht):
            fh.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        for snp, eff, pv in scores:
            chrom, pos = positions[snp]
            a1, a2 = refs[snp]
            line = f"{snp}\t{chrom}\t{pos}\t{a1}\t{a2}\t{eff}\tNA\t{pv:.17g}\tNA\tblink\n"
            manht.write(line)
            if pv < threshold:
                sig.write(line)
                n_sig += 1
    tmp_m.replace(args.out_manht)
    tmp_s.replace(args.out_sig)
    write_audit(args.out_audit, {"model": "blink", "raw_csv": str(raw), "trait": args.trait,
                                "alternate_csv": str(alternate) if alternate in files else None,
                                "selection": "Kansas",
                                "source": "GAPIT_primary_return" if raw == primary else "GAPIT_Kansas_csv",
                                "n_panel": n_panel, "n_reported": len(positions),
                                "n_invariant":len(excluded), "invariant_snps":list(excluded),
                                "n_valid": len(scores), "bonf_hd": threshold,
                                "sig_snps": [s for s, _, p in scores if p < threshold],
                                "n_sig": n_sig, "pca_external_cv": True})


if __name__ == "__main__":
    main()
