"""Max-Cut algorithms: random baseline and spectral rounding."""

import numpy as np
import scipy.sparse.linalg as spla

from graphs import get_normalized_adjacency
from metrics import cut_fraction


def random_cut(G, seed=None):
    """Single random ±1 assignment, one vertex at a time.

    Defined as a single trial: each vertex is +1 or -1 with equal probability.
    Do NOT return best-of-k — averaging happens across seeds in the experiment
    loop, not inside the algorithm.
    """
    n = G.number_of_nodes()
    return np.random.default_rng(seed).choice([-1, 1], size=n)


def spectral_sign_cut(G):
    """Round the smallest eigenvector of M by sign.

    Returns (x, lambda_min) where x[i] = +1 if v[i] >= 0 else -1.
    """
    lambda_min, v = _get_smallest_eigenvector(G)
    x = np.where(v >= 0, 1, -1)
    return x, lambda_min


def _get_smallest_eigenvector(G):
    """Smallest *algebraic* eigenvalue of M and its eigenvector.

    Uses shift-invert anchored at sigma=-2.0. M's eigenvalues lie in [-1, 1],
    so (M + 2I) is positive definite and invertible. Do NOT use which='SM' —
    that returns the smallest *magnitude* eigenvalue (near 0), not the smallest
    algebraic one (near -1).
    """
    M = get_normalized_adjacency(G)
    vals, vecs = spla.eigsh(M, k=1, sigma=-2.0)
    return float(vals[0]), vecs[:, 0]


def threshold_spectral_cut(G, seed=None):
    """Spectral cut with a tunable confidence threshold.

    Uses the same smallest eigenvector as the sign cut, but sweeps a threshold t
    over sorted(|v|): vertices with v_i > t go +1, v_i < -t go -1, the rest stay
    unassigned and are filled by _complete_unassigned. The threshold maximizing
    the cut fraction wins. Returns (x_best, lambda_min).
    """
    lambda_min, v = _get_smallest_eigenvector(G)
    x_best, _, _ = _sweep_thresholds(G, v, seed)
    return x_best, lambda_min


def _sweep_thresholds(G, v, seed=None):
    """Sweep t over sorted(|v|); return the best (x, t, partial).

    For each t: v_i > t -> +1, v_i < -t -> -1, rest unassigned then filled by
    _complete_unassigned. The candidate set is seeded with the plain sign cut
    (t=0, all vertices assigned), so the result is guaranteed >= spectral_sign_cut;
    a swept t wins only if it strictly beats it. Returns (x_best, best_t,
    partial_best) so callers can also report threshold diagnostics. Takes the
    precomputed eigenvector v to avoid recomputing it.
    """
    n = len(v)
    # Seed with the sign cut (t=0, every vertex assigned) so the threshold sweep
    # can never underperform spectral_sign_cut.
    x_sign = np.where(v >= 0, 1, -1)
    best = (cut_fraction(G, x_sign), 0.0, x_sign, x_sign.copy())  # (frac, t, x, partial)
    for t in sorted(np.abs(v)):
        partial = np.zeros(n, dtype=int)
        partial[v > t] = 1
        partial[v < -t] = -1
        x = _complete_unassigned(partial, n, seed=seed)
        frac = cut_fraction(G, x)
        if frac > best[0]:  # strict: ties keep the simpler sign cut (t=0)
            best = (frac, t, x, partial)
    return best[2], best[1], best[3]


def _complete_unassigned(partial_x, n, seed=None):
    """Fill unassigned (zero) entries of partial_x with random ±1.

    Seeded for reproducibility — never touch the global RNG.
    """
    rng = np.random.default_rng(seed)
    x = np.array(partial_x, dtype=int)
    zeros = x == 0
    x[zeros] = rng.choice([-1, 1], size=int(zeros.sum()))
    return x
