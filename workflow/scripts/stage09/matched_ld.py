"""Stage 09. Use the Stage 04 null model for both phenotype and marker scores.

Read in FAM order, use only observed samples and fit the transformation once per trait.
The caller passes the resulting G'G/n and G'y/sqrt(n) to SuSiE-inf.
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from workflow.scripts.stage04.standardize_gwas import gemma_counts, gemma_inputs, gemma_null


def residuals(values, lower, q):
    """Whiten, remove covariates and normalize each remaining column to unit RMS."""
    adjusted = solve_triangular(lower, values, lower=True)
    scale = np.linalg.norm(adjusted, axis=0)
    adjusted -= q @ (q.T @ adjusted)
    norm = np.linalg.norm(adjusted, axis=0)
    # A vector in the covariate span has only roundoff left after projection.
    keep = norm > 1e-10 * scale
    return adjusted[:, keep] * (np.sqrt(len(values)) / norm[keep]), keep


@dataclass
class MatchedModel:
    lower: np.ndarray
    q: np.ndarray
    phenotype: np.ndarray
    ratio: float

    def scores(self, x):
        g, keep = residuals(x, self.lower, self.q)
        return g, g.T @ self.phenotype / np.sqrt(len(g)), keep


def build_model(kin, cov, y, ratio, meansq):
    n = len(y)
    if (kin.shape != (n, n) or not np.isfinite(kin).all() or not np.allclose(kin, kin.T)
            or not np.isfinite(ratio) or ratio < 0):
        raise ValueError("Invalid kinship matrix or null variance ratio")
    if (cov.ndim != 2 or cov.shape[0] != n or not 1 <= cov.shape[1] < n
            or not np.isfinite(cov).all() or not np.all(cov[:, 0] == 1)
            or np.linalg.matrix_rank(cov) != cov.shape[1]):
        raise ValueError("Expected full-rank GEMMA covariates with a leading intercept")
    try:
        lower = cholesky(np.eye(n) + ratio * kin, lower=True)
    except np.linalg.LinAlgError as exc:
        raise ValueError("GEMMA null covariance is not positive definite") from exc
    q = np.linalg.qr(solve_triangular(lower, cov, lower=True))[0]
    # Center before whitening to avoid losing precision for large phenotype offsets.
    transformed, keep = residuals((y - np.mean(y))[:, None], lower, q)
    if not keep[0]:
        raise ValueError("No phenotype variation after adjusting for covariates")
    return MatchedModel(lower, q, transformed[:, 0] * np.sqrt(meansq), ratio)


def load_model(args, full_y):
    """Reject mismatched masks and panels before analyzing any window."""
    values = Path(args.gemma_pheno).read_text().splitlines()
    gemma_y = np.array([np.nan if v == "NA" else float(v) for v in values])
    if not np.array_equal(gemma_y, full_y, equal_nan=True):
        raise ValueError("GEMMA phenotype does not match the Stage 02 trait in FAM order")
    _, _, observed = gemma_counts(args.gemma_log, args.trait_file)
    expected = tuple(Path(p).resolve() for p in (args.gemma_pheno, args.kin, args.covariates))
    if gemma_inputs(args.gemma_log) != expected:
        raise ValueError("GEMMA null model uses another phenotype, kinship or covariate file")
    vg, ve = gemma_null(args.gemma_log)
    kin = np.loadtxt(args.kin, ndmin=2)
    cov = np.loadtxt(args.covariates, ndmin=2)
    use = np.isfinite(full_y)
    if (kin.shape != (len(use), len(use)) or len(cov) != len(use) or observed != use.sum()):
        raise ValueError("GEMMA panel or observed sample count mismatch")
    return build_model(kin[np.ix_(use, use)], cov[use], full_y[use], vg / ve, args.meansq)
