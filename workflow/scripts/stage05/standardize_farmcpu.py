#!/usr/bin/env python3
"""Stage 05: Standardize rMVP FarmCPU CSV using dynamic Bonferroni threshold."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 6:
        sys.exit("Usage: standardize_farmcpu.py <FarmCPU.csv> <bim> <qc_json> <out_sig.tsv> <out_audit.json>")
    raw_csv, bim_p, qc_p, out_p, audit_p = sys.argv[1:6]
    bonf = float(json.loads(Path(qc_p).read_text(encoding="utf-8"))["bonf_p"])
    bim = {}
    with open(bim_p, encoding="utf-8") as fh:
        for line in fh:
            ps = line.split()
            if len(ps) >= 6:
                bim[ps[1]] = (ps[0].replace("Chr", "").replace("chr", ""), ps[3], ps[4], ps[5])

    tmp = Path(out_p + ".tmp")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    n_total = n_sig = 0
    with open(raw_csv, newline="", encoding="utf-8") as fh, tmp.open("w", encoding="utf-8") as out:
        r = csv.DictReader(fh)
        fmap = {k.strip('"'): k for k in (r.fieldnames or [])}
        pcol = [k for k in (r.fieldnames or []) if k.strip('"').endswith(".FarmCPU") or k.strip('"') == "P"][-1]
        out.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tSTAT\tMODEL\n")
        for row in r:
            n_total += 1
            snp = row[fmap["SNP"]].strip('"')
            try:
                pv = float(row[pcol].strip('"'))
            except ValueError:
                continue
            if math.isfinite(pv) and pv < bonf:
                ch, bp, a1, a2 = bim.get(snp, (
                    row[fmap.get("CHROM", fmap.get("CHR"))].strip('"').replace("Chr", ""),
                    row[fmap.get("POS", fmap.get("BP"))].strip('"'), "NA", "NA"
                ))
                eff = row[fmap["Effect"]].strip('"') if "Effect" in fmap else "NA"
                se = row[fmap["SE"]].strip('"') if "SE" in fmap else "NA"
                out.write(f"{snp}\t{ch}\t{bp}\t{a1}\t{a2}\t{eff}\t{se}\t{pv:.6e}\tNA\trmvp_farmcpu\n")
                n_sig += 1
    tmp.replace(out_p)
    tmp_a = Path(audit_p + ".tmp")
    tmp_a.write_text(json.dumps({"model": "rmvp_farmcpu", "n_tested": n_total, "bonf_p": bonf, "n_sig": n_sig}, indent=2) + "\n", encoding="utf-8")
    tmp_a.replace(audit_p)
    print(f"[Stage05 farmcpu] tested={n_total} sig={n_sig}")


if __name__ == "__main__":
    main()
