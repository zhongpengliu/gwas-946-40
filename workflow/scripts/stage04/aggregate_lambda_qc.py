#!/usr/bin/env python3
"""Stage 04 Gate: Aggregate all model x trait lambda_GC metrics into gwas_lambda_qc.tsv."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", nargs="+", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(out) + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        fh.write("Model\tTrait\tN_SNPs_Tested\tExpected_M\tCount_Match\tLambda_GC\tLambda_Gate(0.85-1.15)\tBonf_P\tN_Bonf\tN_Sugg_Total\n")
        for fp in args.inputs:
            d = json.loads(Path(fp).read_text(encoding="utf-8"))
            fh.write(
                f"{d['model']}\t{d['trait']}\t{d['n_snps_tested']}\t{d['expected_M']}\t"
                f"{'PASS' if d['snp_count_match'] else 'WARN_COUNT'}\t{d['lambda_gc']}\t"
                f"{'PASS' if d['lambda_ok'] else 'WARN_LAMBDA'}\t{d['bonf_p']:.6e}\t"
                f"{d['n_bonf']}\t{d['n_sugg_total']}\n"
            )
    tmp.replace(out)


if __name__ == "__main__":
    main()
