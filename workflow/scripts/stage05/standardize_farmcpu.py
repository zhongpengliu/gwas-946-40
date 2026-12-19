#!/usr/bin/env python3
"""Stage 05: Standardize rMVP FarmCPU CSV using the full panel threshold."""
import csv
import json
import math
import sys
from pathlib import Path

from stage05_io import aligned_scan, column, coordinate, marker_columns, number, write_audit


def main():
    if len(sys.argv) != 6:
        sys.exit("Usage: standardize_farmcpu.py <FarmCPU.csv> <bim> <qc_json> <out_sig.tsv> <out_audit.json>")
    raw_csv, bim_p, qc_p, out_p, audit_p = sys.argv[1:6]
    qc = json.loads(Path(qc_p).read_text(encoding="utf-8"))
    bonf = float(qc["bonf_p"])
    if not 0 < bonf <= 1:
        raise ValueError("Invalid FarmCPU Bonferroni cutoff")

    n_total = n_valid = n_flipped = 0
    selected = []
    with open(raw_csv, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        header = [s.strip() for s in next(reader, [])]
        sid, ch, bp = marker_columns(header)
        pcols = [i for i, name in enumerate(header) if name.endswith(".FarmCPU") or name == "P"]
        if len(pcols) != 1:
            raise ValueError(f"Expected one FarmCPU P column in {header}")
        p = pcols[0]
        if header[p] != "P" and header[p] + ".csv" != Path(raw_csv).name:
            raise ValueError("FarmCPU trait header does not match filename")
        # rMVP VCF maps label REF/ALT as A1/A2 in some versions.
        i_alt = column(header, "ALT", required=False)
        i_ref = column(header, "REF", required=False)
        i_a1 = column(header, "A1", required=False)
        i_a2 = column(header, "A2", required=False)
        if i_alt is None and i_ref is None:
            i_ref, i_alt = i_a1, i_a2
        elif i_a1 is not None or i_a2 is not None:
            raise ValueError("Ambiguous FarmCPU allele columns")
        if (i_alt is None) != (i_ref is None):
            raise ValueError("Incomplete FarmCPU allele pair")
        has_pair = i_alt is not None
        beta = column(header, "Effect", required=False)
        se = column(header, "SE", required=False)
        for row, alleles in aligned_scan(reader, header, bim_p):
            n_total += 1
            marker = row[sid].strip()
            pair = (row[i_alt].strip(), row[i_ref].strip()) if has_pair else None
            if pair is not None and pair not in (alleles, alleles[::-1]):
                raise ValueError(f"FarmCPU allele mismatch for {marker}")
            pv = number(row[p], optional=True)
            if pv is None:
                continue
            if not 0 <= pv <= 1:
                raise ValueError(f"Invalid FarmCPU P on line {reader.line_num}: {pv}")
            n_valid += 1
            if pv >= bonf:
                continue
            selected.append((marker, coordinate(row[ch], row[bp]), alleles, pair,
                             row[beta] if beta is not None else "NA",
                             row[se] if se is not None else "NA", pv))
    n_panel = int(qc["n_snps_M"])
    if not n_valid or n_total != n_panel:
        raise ValueError(f"FarmCPU coverage: rows={n_total}, valid={n_valid}, panel={n_panel}")
    if not math.isclose(bonf, float(qc["bonf_alpha"]) / n_panel):
        raise ValueError("FarmCPU cutoff inconsistent with panel size")
    tmp = Path(out_p + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    with tmp.open("w", encoding="utf-8") as out:
        out.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        for snp, (chrom, pos), (a1, a2), pair, eff, err, pv in selected:
            if pair is None:
                # Retain the association, without attributing a sign to an unknown allele.
                eff = "NA"
            elif pair == (a2, a1):
                value = number(eff, optional=True)
                eff = -value if value is not None else "NA"
                n_flipped += 1
            out.write(f"{snp}\t{chrom}\t{pos}\t{a1}\t{a2}\t{eff}\t{err}\t{pv:.16g}\tNA\trmvp_farmcpu\n")
    tmp.replace(out_p)
    write_audit(audit_p, {"model": "rmvp_farmcpu", "n_tested": n_total, "n_valid": n_valid,
                          "panel_snps": n_panel, "bonf_p": bonf, "n_sig": len(selected),
                          "raw_csv": raw_csv, "n_flipped": n_flipped, "alleles_reported": has_pair})
    print(f"[Stage05 farmcpu] tested={n_total} valid={n_valid} sig={len(selected)}")


if __name__ == "__main__":
    main()
