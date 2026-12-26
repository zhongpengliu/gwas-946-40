"""Check the positional inputs used by GWAS before starting a panel-based batch."""
import json
import math
from pathlib import Path

import numpy as np
import pysam

from workflow.genome_meta import indexed_chromosomes
from workflow.scripts.stage02.align_curated_phenotypes import read_unique
from workflow.scripts.stage03.export_covariates import covariate_tables


BASES = {"A", "C", "G", "T"}


def sample_order(path):
    width = 6 if path.suffix == ".fam" else 2
    with path.open() as stream:
        records = [row.split() for row in stream]
    if not records or any(len(row) != width for row in records):
        raise ValueError(f"Expected {width} columns for every sample: {path}")
    order = [row[:2] for row in records]
    if any(iid == "NA" for _, iid in order):
        raise ValueError(f"Ambiguous sample ID NA: {path}")
    if len({iid for _, iid in order}) != len(order):
        raise ValueError(f"Duplicate IID: {path}")
    return order


def check_metrics(qc, n):
    if not isinstance(qc, dict):
        raise ValueError("Expected a QC metrics object")
    positive = ("n_samples", "n_snps_M", "panel30k_snps", "m_eff")
    for key in positive:
        if type(qc.get(key)) is not int or qc[key] < 1:
            raise ValueError(f"Missing or invalid QC count: {key}")
    m = qc["n_snps_M"]
    if qc["n_samples"] != n or max(qc["panel30k_snps"], qc["m_eff"]) > m:
        raise ValueError("Stage01 sample or marker counts disagree with panel")
    if type(qc.get("random_seed")) is not int:
        raise ValueError("Missing or invalid QC random_seed")
    for key in ("bonf_alpha", "sugg_alpha", "bonf_p", "sugg_p", "p_eff", "variant_max_missing_geno"):
        if type(qc.get(key)) not in (int, float) or not math.isfinite(qc[key]):
            raise ValueError(f"Missing or invalid QC threshold: {key}")
    if not (0 < qc["bonf_alpha"] <= qc["sugg_alpha"] <= 1 and 0 <= qc["variant_max_missing_geno"] <= 1):
        raise ValueError("Invalid QC alpha or missingness limit")
    for key, expected in (("bonf_p", qc["bonf_alpha"] / m), ("sugg_p", qc["sugg_alpha"] / m),
                          ("p_eff", qc["bonf_alpha"] / qc["m_eff"])):
        if not math.isclose(qc[key], expected, rel_tol=1e-8):
            raise ValueError(f"QC {key} does not match alpha and marker count")


def bim_rows(path, expected):
    count = 0
    previous = (0, 0)
    with path.open() as stream:
        for count, line in enumerate(stream, 1):
            fields = line.split()
            if len(fields) != 6:
                raise ValueError(f"Malformed BIM at {path}:{count}")
            chrom, snp, _, bp, a, b = fields
            pos = (int(chrom), int(bp))
            if (not 1 <= pos[0] <= 12 or pos[1] < 1 or pos < previous or snp == "."
                    or a == b or a not in BASES or b not in BASES):
                raise ValueError(f"Invalid or unsorted BIM at {path}:{count}")
            previous = pos
            yield snp, (pos[0], pos[1], a, b)
    if count != expected:
        raise ValueError(f"BIM row count {count} differs from QC count {expected}: {path}")


def check_markers(geno, prefix, qc):
    # Keep only the sparse map and chromosome endpoints in memory.
    sparse = dict(bim_rows(geno / f"{prefix}.ldprune_30k.bim", qc["panel30k_snps"]))
    if len(sparse) != qc["panel30k_snps"]:
        raise ValueError("Duplicate sparse BIM markers")
    edges = {}
    for snp, row in bim_rows(geno / f"{prefix}.final_clean.bim", qc["n_snps_M"]):
        if snp in sparse and sparse.pop(snp) != row:
            raise ValueError(f"Sparse and full BIM disagree at {snp}")
        chrom, bp, a, b = row
        if chrom not in edges:
            edges[chrom] = [(bp, snp, a, b), None]
        edges[chrom][1] = (bp, snp, a, b)
    if sparse:
        raise ValueError("Sparse BIM is not a subset of the full panel")
    return edges


def vcf_ids(path, edges, clean, chrom_map=None, names=None):
    """Use the actual index on each chromosome and check the clean map endpoints."""
    try:
        with pysam.TabixFile(str(path)) as tabix:
            headers = list(tabix.header)
            if not headers or not headers[-1].startswith("#CHROM\t"):
                raise ValueError("Missing sample header")
            ids = headers[-1].split("\t")[9:]
            if not ids or len(ids) != len(set(ids)) or not all(ids):
                raise ValueError("Empty or duplicate sample IDs")
            if not any(line.startswith("##FORMAT=<ID=GT,") for line in headers):
                raise ValueError("Missing FORMAT/GT")
            contigs = indexed_chromosomes(tabix.contigs, chrom_map)
            if names is not None:
                names.update(contigs)
            for chrom, endpoints in edges.items():
                if chrom not in contigs:
                    raise ValueError(f"Missing Chr{chrom} in index")
                name = contigs[chrom]
                for bp, snp, a, b in endpoints:
                    records = tabix.fetch(name, bp-1, bp)
                    if not any(r[0] == name and int(r[1]) == bp and {r[3], r[4]} == {a, b}
                               and (not clean or r[2] == snp)
                               for r in (line.split("\t", 5) for line in records)):
                        raise ValueError(f"No matching indexed record at {name}:{bp}")
            return ids
    except (OSError, ValueError, IndexError) as error:
        raise ValueError(f"Invalid VCF or index {path}: {error}") from error


def check_panel(panel: Path, prefix: str, num_pcs: int, ldblock=True, *, chrom_map=None, contigs=None, lengths=None):
    if type(num_pcs) is not int or num_pcs < 1:
        raise ValueError("structure.pca_num_pcs must be a positive integer")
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
    required.append(structure / "admixture/sample_subpop.tsv")
    required.extend(cov / name for name in covariate_tables([], {}, num_pcs))
    root = panel.resolve()
    for path in required:
        if not path.resolve().is_relative_to(root):
            raise ValueError(f"Panel depends on an external link: {path}. Copy the actual file into this panel.")
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty panel input: {path}")

    fam = sample_order(geno / f"{prefix}.final_clean.fam")
    ids = [iid for _, iid in fam]
    for path in (geno / f"{prefix}.ldprune_30k.fam", kin / "kinship.ids.tsv"):
        if sample_order(path) != fam:
            raise ValueError(f"FID/IID order differs from clean FAM: {path}")
    qc = json.loads((geno / "qc_metrics.json").read_text())
    check_metrics(qc, len(ids))
    edges = check_markers(geno, prefix, qc)
    if lengths is not None:
        for chrom, endpoints in edges.items():
            if endpoints[-1][0] > lengths[chrom]:
                raise ValueError(f"Panel exceeds reference FASTA length on chromosome {chrom}")
    if contigs is None:
        contigs = {}
    contigs.update(clean={}, keep={})
    if vcf_ids(geno / f"{prefix}.final_clean.vcf.gz", edges, True, chrom_map, contigs["clean"]) != ids:
        raise ValueError("Clean VCF sample order differs from FAM")
    if not set(ids).issubset(vcf_ids(geno / f"{prefix}.keep.vcf.gz", edges, False, chrom_map, contigs["keep"])):
        raise ValueError("Depth VCF is missing panel samples")
    with (geno / "03.variant_qc/variant_qc_stats.tsv").open() as stats:
        if not {"SNP", "N_HOM_MINOR", "F_MISS"}.issubset(stats.readline().split()) or not stats.readline():
            raise ValueError("Missing variant QC statistics or columns")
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
