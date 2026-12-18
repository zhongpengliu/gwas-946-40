#!/usr/bin/env python3
"""Post hoc Tier 1 sensitivity, holding intervals, representatives and regional QC fixed.

Re-score Stage 08 evidence without refitting any model. Stage 04 gates apply
only to single-locus models. The results do not change the discovery tiers.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import csv
from pathlib import Path

LAMBDA_GATE = "Lambda_Gate(0.85-1.15)"
KEYS = ["Trait", "QTL_ID", "Rep_SNP", "QC_Flag", "Regional_Tier", "Evidence_Tier",
        "Tier1_Min_Lead_r2"]
MODEL_FIELDS = ["CampA_Models", "CampA_Bonf_Models", "CampA_Peff_Models", "CampB_Models"]
REQUIRED = KEYS + MODEL_FIELDS + ["Model_Lead_r2"]
AUDIT_COLUMNS = KEYS + [
    "Tier_Changed", "Missing_Lead_LD_Models", "CampA_QC_Warn_Models", "CampA_QC_Missing_Models",
    "Supporting_Models", "Strict_r2_Floor", "Tier1_Retained_Strict_r2",
    "Tier1_Retained_CampA_QC", "Tier1_Retained_All_Single_Omissions", "Tier1_Lost_If_Omitted",
]


def read_table(path, required):
    with path.open(encoding="utf-8", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        missing = set(required) - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f"{path} missing required columns: {sorted(missing)}")
        for row in rows:
            if None in row or any(not (row[k] or "").strip() for k in required):
                raise ValueError(f"{path}:{rows.line_num} malformed or missing fields")
            yield row


def read_qc(path):
    gates = {}
    for row in read_table(path, ["Trait", "Model", "Count_Match", LAMBDA_GATE]):
        key = row["Trait"], row["Model"]
        if key in gates:
            raise ValueError(f"duplicate Stage 04 QC record: {key}")
        gates[key] = row["Count_Match"] == row[LAMBDA_GATE] == "PASS"
    return gates


def names(models):
    return ",".join(sorted(models)) or "None"


def yn(flag):
    return "Yes" if flag else "No"


def model_set(value):
    return {s.strip() for s in value.split(",")} if value != "None" else set()


def lead_ld(value):
    ld = {}
    for item in value.split(";"):
        model, raw = item.strip().split(":")
        if not model or model in ld:
            raise ValueError(f"invalid or duplicate model: {model}")
        r2 = None if raw == "NA" else float(raw)
        if r2 is not None and not 0 <= r2 <= 1:
            raise ValueError(f"invalid r² for {model}: {raw}")
        ld[model] = r2
    return ld


def audit(row, gates):
    camp_a, bonf, peff, camp_b = (model_set(row[k]) for k in MODEL_FIELDS)
    ld = lead_ld(row["Model_Lead_r2"])
    threshold = float(row["Tier1_Min_Lead_r2"])
    if not 0 < threshold <= 1:
        raise ValueError("invalid Tier1_Min_Lead_r2")
    if not (bonf | peff) <= camp_a or camp_a & camp_b or set(ld) != camp_a | camp_b:
        raise ValueError("inconsistent Camp A/B and model-level LD lists")

    def tier1(models):
        n_bonf = len(models & bonf)
        return (row["QC_Flag"] == "PASS" and (n_bonf >= 1 or len(models & peff) >= 2)
                and (bool(models & camp_b) or n_bonf >= 3))

    strict = max(0.8, threshold)
    eligible = bonf | peff | camp_b
    support = {m for m in eligible if ld[m] is not None and ld[m] >= threshold}
    if not {row["Regional_Tier"], row["Evidence_Tier"]} <= {"Tier 1", "Tier 2", "Tier 3"}:
        raise ValueError("invalid tier")
    if (tier1(eligible) != (row["Regional_Tier"] == "Tier 1") or
            tier1(support) != (row["Evidence_Tier"] == "Tier 1")):
        raise ValueError("Tier 1 cannot be reproduced from exported model evidence")
    missing = {m for m in camp_a if (row["Trait"], m) not in gates}
    warned = {m for m in camp_a - missing if not gates[row["Trait"], m]}
    result = {key: row[key] for key in KEYS}
    result.update(
        Tier_Changed=yn(row["Regional_Tier"] != row["Evidence_Tier"]),
        Missing_Lead_LD_Models=names(m for m in ld if ld[m] is None),
        CampA_QC_Warn_Models=names(warned),
        CampA_QC_Missing_Models=names(missing),
        Supporting_Models=names(support),
        Strict_r2_Floor=strict,
    )
    if row["Evidence_Tier"] == "Tier 1":
        essential = {m for m in support if not tier1(support - {m})}
        result.update(
            Tier1_Retained_Strict_r2=yn(tier1({m for m in support if ld[m] >= strict})),
            Tier1_Retained_CampA_QC=yn(tier1(support - missing - warned)),
            Tier1_Retained_All_Single_Omissions=yn(not essential),
            Tier1_Lost_If_Omitted=names(essential),
        )
    return result


def audit_region(row, gates):
    key = row["Trait"], row["QTL_ID"]
    try:
        return audit(row, gates)
    except ValueError as exc:
        raise ValueError(f"{key}: {exc}") from exc


def audit_rows(master_qtl, lambda_qc, workers):
    if workers < 1:
        raise ValueError("workers must be positive")
    gates = read_qc(lambda_qc)
    rows = list(read_table(master_qtl, REQUIRED))
    seen = set()
    for row in rows:
        key = row["Trait"], row["QTL_ID"]
        if key in seen:
            raise ValueError(f"duplicate region: {key}")
        seen.add(key)
    check = partial(audit_region, gates=gates)
    if workers == 1 or len(rows) < 2:
        records = list(map(check, rows))
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(rows))) as pool:
            records = list(pool.map(check, rows, chunksize=max(1, len(rows) // (workers * 4))))

    return records


def run(master_qtl, lambda_qc, out_tsv, workers=1):
    records = audit_rows(master_qtl, lambda_qc, workers)
    out_tsv.parent.mkdir(exist_ok=True, parents=True)
    tmp = out_tsv.with_name(out_tsv.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, AUDIT_COLUMNS, delimiter="\t", restval="NA")
        writer.writeheader()
        writer.writerows(records)
    tmp.replace(out_tsv)
    print(f"[Stage14] {len(records)} regions audited at fixed representative SNPs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--master-qtl", type=Path, required=True)
    parser.add_argument("--lambda-qc", type=Path, required=True)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.master_qtl, args.lambda_qc, args.out_tsv, args.workers)
