"""Join selected genes to tests by trait, QTL and gene. No trait-specific scoring."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from collections import Counter
from pathlib import Path

import yaml

CORE = """Trait QTL_ID Evidence_Tier Rank Gene_ID Known_Symbol N_Typed_Pheno N_Pheno
Coverage N_Typed_Haps Hap_Test_Status QK_Net_Contrast_P QK_FDR_Trait
Rep_SNP QC_Flag Primary_Model_Min_P Pass_StudyWide_Bonf Max_PIP SuSiE_Converged
In_CS CS_Coverage MAGMA_FDR N_High_Mod N_Func_P Func_Var_Status Func_Var_MLM_P RicePilaf_Rank RicePilaf_Score Evidence_Dimensions_Met
Depth_Status Untyped_Test_Status Untyped_Sensitivity_QK_P MSU7_Note""".split()
FIELDS = CORE + "Batch Study Correction_Scope M_Batch BH_Batch M_Planned BH_Planned".split()
COVERAGE = ("Study Trait Batch Stage08_N_Traits Planned_Traits Included_Traits "
            "N_Candidates N_Estimable M_Batch M_Planned Correction_Scope").split()


def read(path, required):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"Incomplete header: {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row in {path} at line {reader.line_num}")
            yield row


def unique(rows, keys):
    lookup = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        if not all(k.strip() for k in key):
            raise ValueError(f"Empty identifier: {key}")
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
        if gene["Is_TE"] == "Yes":
            continue
        if gene["Is_TE"] != "No" or (key[0],) not in qtls:
            raise ValueError(f"Invalid candidate or QTL: {trait} {key}")
        if key not in tests:
            raise ValueError(f"Missing Stage 11 contrast: {trait} {key}")
        qtl = qtls[(key[0],)]
        test = tests.pop(key)
        ranks[key[0]] += 1
        n, total = int(test["N_Typed_Pheno"]), int(qtl["N_Pheno"])
        if total < 1 or not 0 <= n <= total:
            raise ValueError(f"Invalid sample counts: {trait} {key}")
        row = {**qtl, **gene, **test, "Trait": trait, "Rank": ranks[key[0]],
               "Coverage": n / total}
        if not set(CORE) <= row.keys() or "QK_Net_Contrast_P" not in test:
            raise ValueError(f"Missing candidate data: {trait} {key}")
        yield {field: row[field] for field in CORE}
    if any(not key[0].startswith("Anchor_") for key in tests):
        raise ValueError(f"Unmatched Stage 11 record for {trait}")


def correct(rows, field="BH_Planned"):
    """BH on raw P only. Unavailable planned tests count toward m and retain NA."""
    valid = []
    for i, row in enumerate(rows):
        row[field] = "NA"
        status, raw = row["Hap_Test_Status"], row["QK_Net_Contrast_P"]
        if status == "OK":
            p = float(raw)
            if not math.isfinite(p) or not 0 <= p <= 1:
                raise ValueError("Invalid P for successful contrast")
            valid.append((p, i))
        elif not status or status == "NA" or raw != "NA":
            raise ValueError("Inconsistent status or P for unavailable contrast")
    prev = 1.0
    for rank, (p, i) in enumerate(sorted(valid, reverse=True)):
        prev = min(prev, p * len(rows) / (len(valid) - rank))
        rows[i][field] = prev


def summarize(groups, plan, study_size):
    """Each group retains the source batch, including traits with no candidates."""
    order = plan["traits"] if plan else list(groups)
    if len(set(order)) != len(order) or not groups.keys() <= set(order) or study_size < len(order):
        raise ValueError("Inconsistent candidate family or study size")
    if plan:
        scope = "COMPLETE" if len(groups) == len(order) else "PENDING"
    else:
        scope = "COMPLETE" if study_size == len(groups) else "BATCH_ONLY"
    study = plan["name"] if plan else "NA"
    rows = [row for t in order if t in groups for row in groups[t][1]]
    m = len(rows) if scope == "COMPLETE" else "NA"
    if scope == "COMPLETE":
        correct(rows)
    coverage = []
    for trait in order:
        if trait not in groups:
            continue
        batch, records, batch_m = groups[trait]
        for row in records:
            row.update(Batch=batch, Study=study, M_Batch=batch_m, M_Planned=m, Correction_Scope=scope)
            if scope != "COMPLETE":
                row["BH_Planned"] = "NA"
        coverage.append(dict(Study=study, Trait=trait, Batch=batch, Stage08_N_Traits=study_size,
                             Planned_Traits=len(order) if scope != "BATCH_ONLY" else "NA",
                             Included_Traits=len(groups), N_Candidates=len(records),
                             N_Estimable=sum(r["Hap_Test_Status"] == "OK" for r in records),
                             M_Batch=batch_m, M_Planned=m, Correction_Scope=scope))
    return rows, coverage


def read_batch(root, tag, traits, batch, workers):
    if not traits or len(set(traits)) != len(traits) or workers < 1:
        raise ValueError("Require positive workers and distinct trait names")

    def read_trait(trait):
        return list(collect(trait, root / trait / tag))

    with ThreadPoolExecutor(max_workers=min(workers, len(traits))) as pool:
        groups = dict(zip(traits, pool.map(read_trait, traits)))
    rows = [row for group in groups.values() for row in group]
    correct(rows, "BH_Batch")
    return {t: (batch, records, len(rows)) for t, records in groups.items()}


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--traits", nargs="+", required=True)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--coverage", type=Path)
    args = parser.parse_args()
    plan, size, batch = None, len(args.traits), "NA"
    if args.config:
        cfg = yaml.safe_load(args.config.read_text())
        if cfg["traits"]["gwas_traits"] != args.traits or Path(cfg["output_dir"]) / "traits" != args.root:
            raise ValueError("Stage 13 configuration differs from requested batch")
        plan = cfg["candidate_plan"]
        size = cfg["consensus"]["study_wide_n_traits"]
        batch = Path(cfg["output_dir"]).parent.name
    if args.out.exists() or (args.coverage and args.coverage.exists()):
        raise FileExistsError("Stage 13 output exists")
    groups = read_batch(args.root, args.tag, args.traits, batch, args.workers)
    rows, coverage = summarize(groups, plan, size)
    write_table(args.out, FIELDS, rows)
    if args.coverage:
        write_table(args.coverage, COVERAGE, coverage)
    print(f"Scope={coverage[0]['Correction_Scope']} contrasts={len(rows)} "
          f"status={Counter(r['Hap_Test_Status'] for r in rows)}")


if __name__ == "__main__":
    main()
