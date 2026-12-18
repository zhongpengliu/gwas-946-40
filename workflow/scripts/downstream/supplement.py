"""Combine optional tables for one run after verifying its Stage 14 results."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import re
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stage14 import audit_robustness
from downstream.integrate_known_genes_and_candidates import build_excel


def verify_sensitivity(out, tag, sensitivity, workers=1):
    """Do not publish a same-length Stage 14 file left over from a different run."""
    qc = out / "Stage04_SingleLocus_LMM/gwas_lambda_qc.tsv"
    master = out / f"AllTraits_Master_QTL_Summary.{tag}.tsv"
    current = {}
    for result in audit_robustness.audit_rows(master, qc, workers):
        key = result["Trait"], result["QTL_ID"]
        current[key] = {k: str(result.get(k, "NA")) for k in audit_robustness.AUDIT_COLUMNS}
    for row in sensitivity:
        key = row["Trait"], row["QTL_ID"]
        if current.pop(key, None) != row:
            raise ValueError(f"Stale or duplicate Stage 14 record: {key}")
    if current:
        raise ValueError("Missing Stage 14 records")


def read_tsv(path):
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(p)
    with p.open("r", encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return list(r.fieldnames or []), list(r)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-dir", required=True, type=Path)
    parser.add_argument("--downstream-tag", default="no_bpea")
    parser.add_argument("--workers", type=int, default=1, help="Maximum parallel workers (default 1)")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    tag = args.downstream_tag
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", tag):
        raise ValueError("Invalid downstream tag")
    repo = args.pipeline_dir
    cfg = yaml.safe_load((repo / "config/config.yaml").read_text())
    out = repo / "output"
    data = out / "Downstream_Integration" / tag
    cols, sensitivity = read_tsv(out / f"AllTraits_Tier_Robustness.{tag}.tsv")
    if cols != audit_robustness.AUDIT_COLUMNS:
        raise ValueError("Unexpected Stage 14 columns")
    verify_sensitivity(out, tag, sensitivity, args.workers)
    files = [
        ("S1_Traits_QC", "00_Traits_Overview.tsv"),
        ("S2_KnownGene_Hits", "01_Tier12_QTL_KnownGene_Hits.tsv"),
        ("S3_Unmatched_Candidates", "03_Novel_Star_Candidates_Ranked.tsv"),
        ("S4_Anchor_Direction", "shared_regions/Pleiotropy_Synergy_vs_Tradeoff_Matrix.tsv"),
        ("S5_Ind_Jap_Fst", "pyramiding/Subpop_Allele_Differentiation_Indica_vs_Japonica.tsv"),
        ("S6_Top20_Parents", "pyramiding/Top20_Elite_Breeding_Parents_Per_Trait.tsv"),
    ]
    with ThreadPoolExecutor(max_workers=min(args.workers, len(files))) as pool:
        tables = pool.map(read_tsv, (data / name for label, name in files))
        sheets = [(label, *table) for (label, _), table in zip(files, tables)]
    _, regions = read_tsv(out / f"AllTraits_Master_QTL_Summary.{tag}.tsv")
    count = sum(r["Evidence_Tier"] == "Tier 1" for r in regions)
    limit = cfg["consensus"]["tier1_min_lead_r2"]
    dest = data / "supplement"
    dest.mkdir()
    build_excel(str(dest / "Supplement.xlsx"), sheets)
    (dest / "Summary.md").write_text(
        f"# {len(sheets[0][2])} traits\n\nTier 1 (n = {count}) uses direct LD r² ≥ {limit} "
        "or an identical lead marker. Candidate rankings and allele scores are exploratory.\n")


if __name__ == "__main__":
    main()
