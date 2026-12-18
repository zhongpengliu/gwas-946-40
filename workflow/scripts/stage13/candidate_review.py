"""Join selected genes to tests by trait, QTL and gene. No trait-specific scoring."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from collections import Counter
from pathlib import Path

FIELDS = """Trait QTL_ID Evidence_Tier Rank Gene_ID Known_Symbol N_Typed_Pheno N_Pheno
Coverage N_Typed_Haps Hap_Test_Status QK_Net_Contrast_P QK_FDR_Trait BH_Planned
Rep_SNP QC_Flag Primary_Model_Min_P Pass_StudyWide_Bonf Max_PIP SuSiE_Converged
In_CS CS_Coverage MAGMA_FDR N_High_Mod N_Func_P Func_Var_Status Func_Var_MLM_P RicePilaf_Rank RicePilaf_Score Evidence_Dimensions_Met
Depth_Status Untyped_Test_Status Untyped_Sensitivity_QK_P MSU7_Note""".split()


def read(path, required):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError(f"Incomplete header: {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row in {path} at line {reader.line_num}")
            yield row


def unique(rows, keys):
    lookup = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        if key in lookup:
            raise ValueError(f"Duplicate record: {key}")
        lookup[key] = row
    return lookup


def collect(trait, base):
    keys = ["QTL_ID", "Gene_ID"]
    genes = base / "Stage11_Gene_Haplotype_Valid"
    regions = base / "Stage08_Consensus/Master_QTL_Consensus.tsv"
    qtls = unique(read(regions, ["QTL_ID", "N_Pheno"]), ["QTL_ID"])
    top = unique(read(genes / "Top_Candidate_Genes_Per_QTL.tsv", keys + ["Is_TE"]), keys)
    tests = unique(read(genes / "Top_Gene_Haplotype_Contrasts.tsv", keys + ["Hap_Test_Status"]), keys)
    ranks = Counter()
    for key, gene in top.items():
        if gene["Is_TE"] != "No":
            continue
        if key not in tests:
            raise ValueError(f"Missing Stage 11 contrast: {trait} {key}")
        qtl = qtls[(key[0],)]
        test = tests.pop(key)
        ranks[key[0]] += 1
        n, total = int(test["N_Typed_Pheno"]), int(qtl["N_Pheno"])
        if total < 1 or not 0 <= n <= total:
            raise ValueError(f"Invalid sample counts: {trait} {key}")
        row = {**qtl, **gene, **test, "Trait": trait, "Rank": ranks[key[0]],
               "Coverage": n / total, "BH_Planned": "NA"}
        yield {field: row[field] for field in FIELDS}
    if any(not key[0].startswith("Anchor_") for key in tests):
        raise ValueError(f"Unmatched Stage 11 record for {trait}")


def correct(rows):
    """All selected contrasts count toward m. Non-estimable tests retain NA."""
    valid = []
    for i, row in enumerate(rows):
        if row["Hap_Test_Status"] == "OK":
            p = float(row["QK_Net_Contrast_P"])
            if not math.isfinite(p) or not 0 <= p <= 1:
                raise ValueError("Invalid P for successful contrast")
            valid.append((p, i))
    prev = 1.0
    for rank, (p, i) in enumerate(sorted(valid, reverse=True)):
        prev = min(prev, p * len(rows) / (len(valid) - rank))
        rows[i]["BH_Planned"] = prev


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--traits", nargs="+", required=True)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1 or len(set(args.traits)) != len(args.traits):
        parser.error("Require positive workers and distinct trait names")

    def read_trait(trait):
        return list(collect(trait, args.root / trait / args.tag))

    # The planned family spans all selected traits, including non-estimable contrasts.
    with ThreadPoolExecutor(max_workers=min(args.workers, len(args.traits))) as pool:
        rows = [row for group in pool.map(read_trait, args.traits) for row in group]
    correct(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Planned contrasts: {len(rows)}. Status counts: {Counter(r['Hap_Test_Status'] for r in rows)}")


if __name__ == "__main__":
    main()
