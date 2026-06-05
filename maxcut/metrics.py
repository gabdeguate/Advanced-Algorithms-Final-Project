"""Metrics: cut fraction, smallest eigenvalue, partial-cut quality, runtime."""

import time


def cut_fraction(G, x):
    """Fraction of edges cut by the ±1 assignment x.

    Counts edges (i, j) with x[i] != x[j]. Returns 0.0 for an edgeless graph.
    """
    m = G.number_of_edges()
    if m == 0:
        return 0.0
    cut = sum(1 for u, v in G.edges() if x[u] != x[v])
    return cut / m


def get_lambda_min(G):
    """Smallest algebraic eigenvalue of the normalized adjacency M.

    Delegates to algorithms._get_smallest_eigenvector so the eigensolver lives
    in one place. Imported lazily to avoid a circular import (algorithms uses
    cut_fraction from this module).
    """
    from algorithms import _get_smallest_eigenvector

    lambda_min, _ = _get_smallest_eigenvector(G)
    return lambda_min


def bad_edge_fraction(G, y):
    """Quality of a partial assignment y (entries in {-1, 0, +1}).

    Let S = {i : y[i] != 0}. An edge incident to S is bad when either both
    endpoints are in S on the same side (y[i] == y[j] != 0) or exactly one
    endpoint is in S. Returns bad / max(1, edges incident to S).
    """
    bad = 0
    incident = 0
    for u, v in G.edges():
        in_u = y[u] != 0
        in_v = y[v] != 0
        if not in_u and not in_v:
            continue
        incident += 1
        if in_u and in_v:
            if y[u] == y[v]:
                bad += 1
        else:
            bad += 1
    return bad / max(1, incident)


def measure_runtime(func, *args):
    """Run func(*args), return (result, elapsed_seconds) via perf_counter."""
    start = time.perf_counter()
    result = func(*args)
    elapsed = time.perf_counter() - start
    return result, elapsed
