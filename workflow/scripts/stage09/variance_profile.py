"""Profile the two SuSiE-inf MLE variances. Use the installed public susie() for each effect sweep.

The bounds, expected squared error and single-effect priors are those of SuSiE-inf 1.4.
Write s = sigma² / meansq, g = p tau² / meansq, r = g / s. At fixed r the
objective is (n log(s) + logdet(I + r X'X/p) + B(r)/s) / 2 plus a constant.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq


# A small change between two early sweeps can precede a long drift. Stage 12
# checks the same limits before accepting an apparently converged window.
PROFILE_TOL = 1e-7
STABLE_SWEEPS = 3
SCORE_LIMIT = 2e-5
MAX_SWEEPS = 300


def solve_variances(n, eigen, score, term, meansq):
    """Return sigma², tau² and the largest projected gradient in scaled coordinates."""
    p = len(eigen)
    if (n < 1 or not p or not np.isfinite(meansq) or meansq <= 0
            or np.shape(score) != (p,) or np.shape(term) != (p,)
            or np.any(eigen < 0) or not np.isfinite([eigen, score, term]).all()):
        raise ValueError("Invalid SuSiE-inf variance problem")
    low_s, high_s = .2, 1.2
    low_g, high_g = p*1e-12/meansq, 1.2
    if not 0 < low_g < high_g:
        raise ValueError("Incompatible variance bounds for this mean square")
    x = eigen/p
    a = 2*term/meansq
    b = score**2/(p*meansq)
    derivative = b+x*a

    def profile(r):
        inv = 1/(1+r*x)
        error = n + np.dot(a-r*b, inv)
        lo, hi = max(low_s, low_g/r), min(high_s, high_g/r)
        s = min(hi, max(lo, error/n))
        obj = .5*(n*np.log(s) + np.log1p(r*x).sum() + error/s)
        dr = .5*(np.dot(x, inv)-np.dot(derivative, inv*inv)/s)
        ds = .5*(n-error/s)/s
        # If the active bound fixes g, the minimizing s follows g/r.
        slope = dr
        if (error/n < lo and low_g/r > low_s) or (error/n > hi and high_g/r < high_s):
            slope -= ds*s/r
        return obj, slope, s, ds-dr*r/s, dr/s

    # Include all corners and interior score crossings. Check the final KKT residual in 2D.
    ends = [low_g/high_s, low_g/low_s, high_g/high_s, high_g/low_s]
    grid = np.unique(np.r_[np.geomspace(min(ends), max(ends), 81), ends])
    slopes = [profile(r)[1] for r in grid]
    candidates = list(ends)
    for i in range(1, len(grid)):
        if slopes[i-1] <= 0 <= slopes[i]:
            candidates.append(brentq(lambda r: profile(r)[1], grid[i-1], grid[i],
                                     xtol=1e-15, rtol=1e-14))
    r = min(candidates, key=lambda ratio: profile(ratio)[0])
    obj, _, s, ds, dg = profile(r)
    point = np.clip([s, r*s], [low_s, low_g], [high_s, high_g])
    projected = np.clip(point-[ds, dg], [low_s, low_g], [high_s, high_g])
    residual = float(np.max(np.abs(point-projected)))
    if not np.isfinite([obj, s, ds, dg, residual]).all():
        raise ValueError("Non-finite profile likelihood or score")
    return float(point[0]*meansq), max(1e-12, float(point[1]*meansq/p)), residual


def fit_profile(solver, z, ld, n, effects, meansq, limit=MAX_SWEEPS):
    """Use the native single-effect updates with variance estimation disabled for one sweep."""
    p = len(z)
    eigen, vectors = eigh(ld)
    eigen = np.maximum(n*eigen, 0.)
    scores = vectors.T @ (np.sqrt(n)*z)
    prob = np.full((p,effects), 1./p)
    mu = np.zeros_like(prob)
    prior = np.full(effects, .2)
    s, t = 1., 0.
    stable = 0
    worst = 0.
    for iteration in range(1, limit+1):
        previous = prob.copy()
        # The package can change the supplied arrays in place. Its inner convergence
        # flag concerns only one sweep. Check the *joint* updates separately below.
        fit = solver(z, meansq, n, effects, V=vectors, Dsq=eigen, pi0=None,
                     PIP=prob, mu=mu, ssq=prior, sigmasq=s, tausq=t,
                     est_ssq=True, est_sigmasq=False, est_tausq=False,
                     maxiter=1, PIP_tol=PROFILE_TOL, method="MLE", verbose=False)
        prob, mu, prior = fit["PIP"], fit["mu"], fit["ssq"]
        precision = fit["omega"]
        if (np.any(precision <= 0) or not np.isfinite(precision).all()
                or not np.allclose(prob.sum(axis=0), 1., atol=1e-10, rtol=0)):
            raise ValueError("Invalid single-effect probabilities or precision")

        # E[diag(V'bb'V)] under independent single-effect posteriors.
        components = prob*mu
        first = vectors.T @ components.sum(axis=1)
        moment = (prob*(mu*mu+1/precision)).sum(axis=1)
        second = first*first - np.sum((vectors.T @ components)**2,axis=1)
        second += np.einsum("ij,i,ij->j", vectors, moment, vectors)
        term = .5*eigen*second - first*scores
        old_s, old_t = s, t
        s, t, residual = solve_variances(n, eigen, scores, term, meansq)
        worst = max(worst, residual)
        # Check both the single effects and the marginal PIP used to rank genes.
        marginal_delta = np.max(np.abs(np.prod(1-previous, axis=1) - np.prod(1-prob, axis=1)))
        pip_delta = float(max(np.max(np.abs(previous-prob)), marginal_delta))
        variance_delta = float(max(abs(s-old_s), p*abs(t-old_t))/meansq)
        if residual > SCORE_LIMIT:
            print(f"WARNING: profile score {residual:.6g} at iteration {iteration}")
            stable = 0
            break
        stable = stable+1 if max(pip_delta, variance_delta) < PROFILE_TOL else 0
        if stable >= STABLE_SWEEPS:
            break
    diagnostics = dict(iterations=iteration, stable_sweeps=stable, pip_delta=pip_delta,
                       scaled_variance_delta=variance_delta, max_projected_score=worst)
    return dict(PIP=prob, sigmasq=s, tausq=t, converged=(stable >= STABLE_SWEEPS), diagnostics=diagnostics)


def cutoff_groups(prob, sets, coverage):
    """Find credible sets whose last included probability also occurs outside."""
    for effect, weights in enumerate(prob.T):
        order = np.argsort(weights)[::-1]
        size = 1 + np.searchsorted(np.cumsum(weights[order]), coverage)
        if size >= len(order):
            continue
        cutoff = weights[order[size-1]]
        tied = set(map(int, np.flatnonzero(np.isclose(weights, cutoff, atol=1e-12, rtol=1e-10))))
        if len(tied) < 2:
            continue
        core = set(order[:size]) - tied
        for rank, indices in enumerate(sets):
            members = set(indices)
            if len(members)==size and members-tied==core and tied-members:
                yield rank, effect, sorted(tied & members), sorted(tied-members), cutoff


def stable_sets(prob, sets, x, keys, coverage):
    """Resolve interchangeable predictors by genomic order, preserving the set size and coverage."""
    result = [list(indices) for indices in sets]
    for rank, effect, inside, outside, _ in cutoff_groups(prob, sets, coverage):
        tied = inside + outside
        # A numerical tie alone does not imply the same predictor or LD purity.
        if not all(np.allclose(x[:,i], x[:,inside[0]], atol=1e-12, rtol=1e-12) for i in tied):
            continue
        take = sorted(tied, key=keys.__getitem__)[:len(inside)]
        proposed = sorted((set(sets[rank])-set(inside)).union(take))
        if np.sum(prob[proposed,effect]) >= coverage:
            result[rank] = proposed
    return [list(s) for s in dict.fromkeys(tuple(group) for group in result)]


def boundary_ties(prob, sets, names, coverage):
    """List alternatives tied across a reported credible-set boundary without adding SNPs."""
    return [dict(cs=f"CS{rank+1}", effect=effect+1, probability=float(cutoff),
                 inside=[names[i] for i in inside], outside=[names[i] for i in outside])
            for rank, effect, inside, outside, cutoff in cutoff_groups(prob, sets, coverage)]
