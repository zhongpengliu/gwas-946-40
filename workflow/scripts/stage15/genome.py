"""Read the rice PLINK panel and standardized associations. Row indices always refer to BIM."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from workflow.genome_meta import NIPPONBARE_LENGTHS, read_fasta_chrom_lengths, require_nuclear_chromosomes
from workflow.scripts.stage04.standardize_gwas import STD_HDR, genomic_inflation
from .source import read_json


_DEFAULT_LEN = np.array([0, *(NIPPONBARE_LENGTHS[c] for c in range(1, 13))], dtype=np.int64)
LENGTH = _DEFAULT_LEN.copy()
OFFSET = np.r_[0, 0, np.cumsum(LENGTH[1:-1] + 4_000_000)].astype(np.int64)
SPAN = int(OFFSET[-1] + LENGTH[-1])
CENTER = ((OFFSET + LENGTH / 2)[1:]).astype(np.float64)
_EXPLICIT_LENGTHS = False
MAX_RICE_CHR_BP = 120_000_000


def span() -> int:
    return int(OFFSET[-1] + LENGTH[-1])


def configure_genome_lengths(lengths_by_chr: dict[int, int] | None = None, *, explicit: bool = False) -> int:
    """Update rice Chr1..Chr12 coordinate geometry in-place so all Stage 15 modules share exact assembly bounds."""
    global SPAN, _EXPLICIT_LENGTHS
    LENGTH[:] = _DEFAULT_LEN
    if lengths_by_chr:
        for c, val in lengths_by_chr.items():
            if 1 <= int(c) <= 12 and int(val) >= 1:
                LENGTH[int(c)] = int(val)
    OFFSET[0] = 0
    OFFSET[1] = 0
    OFFSET[2:] = np.cumsum(LENGTH[1:-1] + 4_000_000)
    CENTER[:] = (OFFSET + LENGTH / 2)[1:]
    SPAN = int(OFFSET[-1] + LENGTH[-1])
    _EXPLICIT_LENGTHS = bool(explicit and lengths_by_chr)
    return SPAN


def configure_source_geometry(prefix, ref_fasta=None, chrom_map=None, *, before_options=True):
    """Use exact FASTA lengths, or extend default bounds to include the available BIM."""
    lengths = read_fasta_chrom_lengths(ref_fasta, chrom_map)
    if lengths:
        require_nuclear_chromosomes(lengths)
        return configure_genome_lengths(lengths, explicit=True)
    bounds = dict(NIPPONBARE_LENGTHS)
    bim = Path(str(prefix) + ".bim")
    if before_options and bim.is_file():
        for chunk in pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 3], dtype={0: str, 3: np.int64},
                                 chunksize=250000):
            for name, bp in chunk.groupby(0)[3].max().items():
                c = int(name.lower().removeprefix("chr"))
                if c not in bounds or not 1 <= bp <= MAX_RICE_CHR_BP:
                    raise ValueError(f"Invalid BIM coordinate {name} {bp}")
                bounds[c] = max(bounds[c], int(bp))
    return configure_genome_lengths(bounds)


class Panel:
    def __init__(self, prefix, n_samples, n_snps):
        self.bed = Path(str(prefix) + ".bed")
        self.n = n_samples
        df = pd.read_csv(str(prefix)+".bim", sep=r"\s+", header=None, keep_default_na=False,
                         dtype={0: str, 1: str, 3: np.int64, 4: str, 5: str})
        if df.shape != (n_snps, 6):
            raise ValueError("BIM dimensions differ from Stage01")
        self.snp = pd.Index(df[1])
        self.chrom = df[0].str.lower().str.removeprefix("chr").to_numpy(dtype=int)
        self.bp = df[3].to_numpy()
        self.a1, self.a2 = df[4].to_numpy(), df[5].to_numpy()
        if (not self.snp.is_unique or (self.snp == ".").any() or not df[4].isin(list("ACGT")).all()
                or not df[5].isin(list("ACGT")).all() or (self.a1 == self.a2).any()):
            raise ValueError("Invalid biallelic markers in BIM")
        if np.any((self.chrom < 1) | (self.chrom > 12)) or np.any((self.bp < 1) | (self.bp > MAX_RICE_CHR_BP)):
            raise ValueError("Outside rice nuclear chromosome coordinates")
        if np.any(self.bp > LENGTH[self.chrom]):
            if _EXPLICIT_LENGTHS:
                raise ValueError("Marker position exceeds reference FASTA chromosome length")
            # Auto-adapt when running on a non-Nipponbare rice panel without an indexed FASTA
            expanded = {c: int(LENGTH[c]) for c in range(1, 13)}
            for c in range(1, 13):
                mask = self.chrom == c
                if mask.any():
                    expanded[c] = max(expanded[c], int(self.bp[mask].max()))
            configure_genome_lengths(expanded, explicit=False)
        self.gx = self.bp + OFFSET[self.chrom]
        if np.any(np.diff(self.gx) < 0):
            raise ValueError("Expected a coordinate-sorted PLINK panel")

    def region(self, c, left, right):
        lo = self.gx.searchsorted(OFFSET[c]+max(1, left))
        hi = self.gx.searchsorted(OFFSET[c]+min(LENGTH[c], right), side="right")
        return np.arange(lo, hi)

    def index(self, snp, chrom=None, bp=None):
        if snp not in self.snp:
            raise ValueError(f"Missing marker in BIM: {snp}")
        i = self.snp.get_loc(snp)
        if chrom is not None and (self.chrom[i] != int(chrom) or self.bp[i] != int(bp)):
            raise ValueError(f"Wrong position for {snp}")
        return i

    def dosages(self, indices):
        """Decode only requested rows from SNP-major PLINK BED into counts of BIM A1."""
        stride = (self.n+3)//4
        with self.bed.open("rb") as file:
            if file.read(3) != bytes([108, 27, 1]) or self.bed.stat().st_size != 3+stride*len(self.snp):
                raise ValueError(f"Invalid SNP-major PLINK data: {self.bed}")
        bed = np.memmap(self.bed, dtype="u1", mode="r", offset=3, shape=(len(self.snp), stride))
        packed = bed[np.asarray(indices, dtype=int)]
        codes = (packed[:, :, None] >> np.arange(0, 8, 2, dtype="u1")) & 3
        return np.array([2., np.nan, 1., 0.])[codes.reshape(len(packed), stride*4)[:, :self.n]]


def paired_ld(lead, matrix):
    """Squared Pearson correlation with pairwise-complete genotypes, never impute missing LD."""
    paired = np.isfinite(matrix) & np.isfinite(lead)
    n = paired.sum(axis=1)
    def centered(data):
        means = np.where(paired, data, 0.).sum(axis=1) / np.maximum(n, 1)
        return np.where(paired, data-means[:, None], 0.)
    a = centered(lead)
    b = centered(matrix)
    scale = (a*a).sum(axis=1)*(b*b).sum(axis=1)
    out = np.full(len(n), np.nan)
    np.divide((a*b).sum(axis=1)**2, scale, where=(n >= 2) & (scale > 0), out=out)
    return np.minimum(out, 1.), n


@dataclass
class Scan:
    p: np.ndarray
    beta: np.ndarray
    se: np.ndarray
    top: int


def read_scan(path, model, panel):
    """Read once, preserving all P values. Some models legitimately omit filtered markers."""
    p, beta, se = [np.full(len(panel.snp), np.nan) for _ in range(3)]
    top = None
    fields = {k: str for k in ("SNP", "MODEL", "A1", "A2")}
    fields.update(CHR=int, BP=np.int64, P=np.float64, BETA=np.float64, SE=np.float64)
    # pandas 3.1 provides round-trip parsing by default and deprecates the old option.
    precision = {} if np.lib.NumpyVersion(pd.__version__) >= "3.1.0" else {"float_precision": "round_trip"}
    with pd.read_csv(path, sep="\t", keep_default_na=False, na_values={"SE": ["NA"]},
                     dtype=fields, chunksize=200_000, **precision) as reader:
        for rows in reader:
            if rows.columns.tolist() != STD_HDR or not len(rows):
                raise ValueError(f"Invalid scan header or empty scan: {path}")
            idx = panel.snp.get_indexer(rows.SNP)
            if ((idx < 0).any() or np.isfinite(p[idx]).any() or rows.SNP.duplicated().any()
                    or not rows.MODEL.eq(model).all()):
                raise ValueError(f"Missing, foreign or duplicate model markers: {path}")
            for key, ref in (("CHR", panel.chrom), ("BP", panel.bp), ("A1", panel.a1), ("A2", panel.a2)):
                if not np.array_equal(rows[key].to_numpy(), ref[idx]):
                    raise ValueError(f"{key} disagrees with BIM: {path}")
            prob = rows.P.to_numpy()
            if (not ((prob > 0) & (prob <= 1)).all() or not np.isfinite(rows.BETA).all()
                    or not (rows.SE.isna() | (np.isfinite(rows.SE) & (rows.SE > 0))).all()):
                raise ValueError(f"Invalid model statistic: {path}")
            p[idx], beta[idx], se[idx] = prob, rows.BETA, rows.SE
            best = idx[np.argmin(prob)]
            if top is None or p[best] < p[top]:
                top = int(best)
    if top is None:
        raise ValueError(f"No valid model records: {path}")
    return Scan(p, beta, se, top)


def checked_scan(batch, trait, model, panel):
    stem = str(batch.stem(trait, model))
    meta = read_json(Path(stem+".lambda.json"))
    counts = batch.scans[trait][model]
    scan = read_scan(stem+".gwas.tsv", model, panel)
    i = scan.top
    valid = np.isfinite(scan.p)
    lam = genomic_inflation(scan.p[valid])
    expected = dict(model=model, trait=trait, expected_M=len(panel.snp),
                    expected_tested_M=counts["Expected_Tested_M"], n_raw=counts["N_Raw"],
                    n_analyzed=counts["N_Analyzed"], n_invalid=counts["N_Invalid"],
                    n_snps_tested=valid.sum(), n_without_se=(valid & ~np.isfinite(scan.se)).sum(),
                    lambda_gc=round(lam, 5), lambda_ok=bool(.85 <= lam <= 1.15),
                    top=dict(snp=panel.snp[i], chr=str(panel.chrom[i]), bp=str(panel.bp[i]), p=scan.p[i]))
    for key, col in (("bonf_p", "n_bonf"), ("sugg_p", "n_sugg_total")):
        expected[key] = batch.qc[key]
        expected[col] = (scan.p < batch.qc[key]).sum()
    if (valid.sum() != counts["N_SNPs_Tested"] or round(lam, 5) != counts["Lambda_GC"]
            or expected["lambda_ok"] != (counts["Lambda_Gate"] == "PASS")):
        raise ValueError(f"Counts or lambda differ from Stage04: {trait} {model}")
    for k, v in expected.items():
        if meta[k] != v:
            raise ValueError(f"Scan disagrees with Stage04 {k}: {trait} {model}")
    return scan
