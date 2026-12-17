"""Check the positional inputs used by GWAS before starting a panel-based batch."""
import gzip
import json
from pathlib import Path

import numpy as np

from workflow.scripts.stage02.align_curated_phenotypes import read_unique
from workflow.scripts.stage03.export_covariates import covariate_tables


def sample_order(path):
    with path.open() as stream:
        order = [row.split()[:2] for row in stream]
    if not order or any(len(pair) != 2 for pair in order):
        raise ValueError(f"Invalid FID/IID records: {path}")
    if len({iid for _, iid in order}) != len(order):
        raise ValueError(f"Duplicate IID: {path}")
    return order


def vcf_ids(path):
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                ids = line.rstrip("\r\n").split("\t")[9:]
                if ids and len(ids) == len(set(ids)):
                    return ids
                break
    raise ValueError(f"Invalid VCF sample header: {path}")


def check_panel(panel: Path, prefix: str, num_pcs: int, ldblock=True):
    geno = panel / "Stage01_GenotypeQC"
    structure = panel / "Stage03_StructureLD"
    cov = structure / "covariates"
    kin = structure / "kinship"
    required = [geno / "qc_metrics.json", geno / "03.variant_qc/variant_qc_stats.tsv",
                structure / "ld_decay/ld_decay.summary.tsv",
                kin / "kinship.ids.tsv", kin / "kinship.sXX.txt"]
    if ldblock:
        required.append(structure / "ldblock/global_ldblock.done")
    required.extend(geno / f"{prefix}.{suffix}" for suffix in (
        "final_clean.bed", "final_clean.bim", "final_clean.fam", "final_clean.vcf.gz",
        "final_clean.vcf.gz.tbi", "keep.vcf.gz", "keep.vcf.gz.tbi",
        "ldprune_30k.bed", "ldprune_30k.bim", "ldprune_30k.fam"))
    for path in required:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty panel input: {path}")

    fam = sample_order(geno / f"{prefix}.final_clean.fam")
    ids = [iid for _, iid in fam]
    for path in (geno / f"{prefix}.ldprune_30k.fam", kin / "kinship.ids.tsv"):
        if sample_order(path) != fam:
            raise ValueError(f"FID/IID order differs from clean FAM: {path}")
    if vcf_ids(geno / f"{prefix}.final_clean.vcf.gz") != ids:
        raise ValueError("Clean VCF sample order differs from FAM")
    # keep.vcf.gz predates sample QC and may contain additional samples.
    if not set(ids).issubset(vcf_ids(geno / f"{prefix}.keep.vcf.gz")):
        raise ValueError("Depth VCF is missing panel samples")
    qc = json.loads((geno / "qc_metrics.json").read_text())
    if qc.get("n_samples") != len(ids):
        raise ValueError("Stage01 sample count differs from FAM")
    for name, key in (("final_clean", "n_snps_M"), ("ldprune_30k", "panel30k_snps")):
        bed = geno / f"{prefix}.{name}.bed"
        count = qc.get(key, 0)
        with bed.open("rb") as stream:
            if (stream.read(3) != b"\x6c\x1b\x01" or count <= 0 or
                    bed.stat().st_size != 3 + count * ((len(ids) + 3) // 4)):
                raise ValueError(f"Inconsistent BED size or format: {bed}")

    subpop = read_unique(structure / "admixture/sample_subpop.tsv", "\t", "Sample", ("Subpop",))
    if set(subpop) != set(ids) or any(not r["Subpop"].strip() for r in subpop.values()):
        raise ValueError("Incomplete or mismatched sample subpopulations")
    if not isinstance(num_pcs, int) or num_pcs < 1:
        raise ValueError("Expected a positive number of PCs")
    cols = [f"PC{i}" for i in range(1, num_pcs + 1)]
    rows = read_unique(cov / "pca_covariates.tsv", "\t", "IID", ["FID", *cols])
    if list(rows) != ids:
        raise ValueError("PC sample order differs from clean FAM")
    pcs = {iid: [row[c] for c in cols] for iid, row in rows.items()}
    for name, expected in covariate_tables(fam, pcs, num_pcs).items():
        with (cov / name).open() as stream:
            if [line.rstrip("\r\n").split("\t") for line in stream] != expected:
                raise ValueError(f"Covariates do not match FAM and PC table: {name}")
    matrix = np.loadtxt(kin / "kinship.sXX.txt", ndmin=2)
    if (matrix.shape != (len(ids), len(ids)) or not np.isfinite(matrix).all()
            or not np.allclose(matrix, matrix.T, atol=1e-8, rtol=1e-7)):
        raise ValueError("Kinship must be finite, symmetric and match the FAM dimensions")
    return ids
