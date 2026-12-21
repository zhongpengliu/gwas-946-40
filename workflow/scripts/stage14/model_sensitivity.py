"""Separate fixed-region re-scoring from the actual no-Fast3 interval reconstruction."""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from workflow.scripts.stage08.build_qtl_consensus import tier1_supported
from workflow.scripts.stage08.sensitivity import read_sensitivity
from workflow.scripts.stage14.audit_robustness import KEYS, MODEL_FIELDS, REQUIRED, lead_ld, model_set
from workflow.tables import table

COLUMNS = (
    KEYS
    + """Strict_r2_Floor Strict_Tier Pheno_LD_Tier Omission_Tiers Worst_Single_Omission
Lower_If_Omitted Fast3_Evidence Fast3_N_Sig Fixed_Without_Fast3 Rebuilt_Status Rebuilt_QTLs
Rebuilt_Representatives Rebuilt_Overlap_Tiers Rebuilt_Same_Rep_Tier""".split()
)
ORDER = ("Tier 1", "Tier 2", "Tier 3", "NO_SUPPORT")


def reassess(row, matches, evidence, n_sig):
    """Apply the same regional rules with fixed bounds, representative and QC."""
    a, bonf, peff, b = [model_set(row[k]) for k in MODEL_FIELDS]
    models = a | b
    ld = lead_ld(row["Model_Lead_r2"])
    floor = float(row["Tier1_Min_Lead_r2"])
    if set(ld) != models or a & b or not bonf | peff <= a or not 0 < floor <= 1:
        raise ValueError("Inconsistent model evidence")

    def grade(keep, cutoff, values):
        if not keep:
            return "NO_SUPPORT"
        if row["QC_Flag"] != "PASS":
            return "Tier 3"
        linked = {m for m in keep if values[m] is not None and values[m] >= cutoff}
        if tier1_supported(len(bonf & linked), len(peff & linked), len(b & linked)):
            return "Tier 1"
        if bonf & keep or len(peff & keep) >= 2 or (a & keep and b & keep) or len(b & keep) >= 2:
            return "Tier 2"
        return "Tier 3"

    baseline = row["Evidence_Tier"]
    if models and grade(models, floor, ld) != baseline:
        raise ValueError("Could not reproduce the formal tier from exported model evidence")
    strict = max(0.8, floor)
    fixed = {m: grade(models - {m}, floor, ld) for m in sorted(models)}
    lower = [m for m in fixed if ORDER.index(fixed[m]) > ORDER.index(baseline)]
    pheno = "NA"
    if row.get("Model_Lead_r2_Pheno") and models:
        observed = lead_ld(row["Model_Lead_r2_Pheno"])
        if set(observed) != models:
            raise ValueError("Inconsistent observed-sample LD")
        pheno = grade(models, floor, observed)
    out = {k: row[k] for k in KEYS}
    out.update(
        Strict_r2_Floor=str(strict),
        Strict_Tier=grade(models, strict, ld),
        Pheno_LD_Tier=pheno,
        Omission_Tiers=";".join(f"{m}={v}" for m, v in fixed.items()) or "NA",
        Worst_Single_Omission=max(fixed.values(), key=ORDER.index, default="NA"),
        Lower_If_Omitted=",".join(lower) or "None",
        Fast3_Evidence=evidence,
        Fast3_N_Sig=str(n_sig),
        Fixed_Without_Fast3="NA",
        Rebuilt_Status="NOT_INFORMATIVE",
        Rebuilt_QTLs="NA",
        Rebuilt_Representatives="NA",
        Rebuilt_Overlap_Tiers="NA",
        Rebuilt_Same_Rep_Tier="NA",
    )
    if evidence not in {"ELIGIBLE", "DIAGNOSTIC_ONLY", "DISABLED"} or n_sig < 0:
        raise ValueError("Invalid Fast3 evidence")
    if evidence != "ELIGIBLE" or n_sig == 0:
        if n_sig or "fast3_qtn" in models:
            raise ValueError("Ineligible Fast3 hit entered model evidence")
        return out
    if not matches:
        raise ValueError("Missing no-Fast3 overlap record")
    valid = [r for r in matches if r["Change"] != "LOST"]
    if any(r["Without_Evidence_Tier"] not in ORDER[:3] for r in valid):
        raise ValueError("Unknown no-Fast3 tier")

    def joined(key):
        return ";".join(r["Without_" + key] for r in valid) or "NA"

    same = [r["Without_Evidence_Tier"] for r in valid if r["Without_Rep_SNP"] == row["Rep_SNP"]]
    out.update(
        Fixed_Without_Fast3=fixed.get("fast3_qtn", baseline),
        Rebuilt_Status=";".join(r["Change"] for r in matches),
        Rebuilt_QTLs=joined("QTL_ID"),
        Rebuilt_Representatives=joined("Rep_SNP"),
        Rebuilt_Overlap_Tiers=joined("Evidence_Tier"),
        Rebuilt_Same_Rep_Tier=";".join(same) or "NA",
    )
    return out


def summarize(master, comparisons, summaries):
    grouped = defaultdict(list)
    for trait, rows in comparisons.items():
        for row in rows:
            if row["QTL_ID"] != "NA":
                grouped[trait, row["QTL_ID"]].append(row)
    results = []
    for row in master:
        t, q = row["Trait"], row["QTL_ID"]
        info = summaries[t]
        results.append(reassess(row, grouped[t, q], info["Fast3_Evidence"], int(info["Fast3_N_Sig"])))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--master", type=Path, required=True)
    p.add_argument("--summary", type=Path, required=True)
    p.add_argument("--tag", required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    _, master = table(args.master, REQUIRED + ["Model_Lead_r2_Pheno", "CHR", "Start", "End"])
    _, rows = table(args.summary, ["Trait", "Fast3_Evidence", "Fast3_N_Sig", "Total_QTLs"])
    summaries = {r["Trait"]: r for r in rows}
    if len(summaries) != len(rows) or {r["Trait"] for r in master} - summaries.keys():
        raise ValueError("Unexpected or duplicate summary trait")
    comparisons = {}
    for t, info in summaries.items():
        path = args.master.parent / "traits" / t / args.tag / "Stage08_Consensus/Fast3_Sensitivity.tsv"
        signals = [r for r in master if r["Trait"] == t]
        if len(signals) != int(info["Total_QTLs"]):
            raise ValueError(f"Wrong number of consensus signals for {t}")
        comparisons[t], _ = read_sensitivity(path, t, signals)
    results = summarize(master, comparisons, summaries)
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
