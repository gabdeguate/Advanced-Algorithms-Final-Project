"""Graph generators for the spectral vs random Max-Cut comparison.

Graph families plus the normalized adjacency matrix used by the spectral
algorithms. All graphs are unweighted; nodes are integers 0..n-1.
"""

import itertools

import networkx as nx
import numpy as np
import scipy.sparse as sp


def make_bipartite(n, p, seed=None):
    """Random bipartite graph. L = 0..n//2-1, R = n//2..n-1.

    Each (u in L, v in R) pair gets an edge independently with probability p.
    No intra-side edges. Nodes are tagged with side 0 (L) or 1 (R).
    """
    rng = np.random.default_rng(seed)
    half = n // 2

    G = nx.Graph()
    G.add_nodes_from(range(half), side=0)
    G.add_nodes_from(range(half, n), side=1)

    mask = rng.random((half, n - half)) < p
    us, vs = np.nonzero(mask)
    G.add_edges_from((int(u), int(v) + half) for u, v in zip(us, vs))
    return G


def make_noisy_bipartite(n, p, eta, seed=None):
    """Bipartite graph with intra-side noise edges.

    Start from make_bipartite, then add exactly floor(eta * m) edges drawn
    uniformly without replacement from L x L union R x R (no self-loops, no
    duplicates). eta=0 reproduces make_bipartite exactly.
    """
    G = make_bipartite(n, p, seed)
    m = G.number_of_edges()
    n_noise = int(np.floor(eta * m))
    if n_noise == 0:
        return G

    rng = np.random.default_rng(seed)
    half = n // 2
    candidates = [
        e
        for e in itertools.chain(
            itertools.combinations(range(half), 2),
            itertools.combinations(range(half, n), 2),
        )
        if not G.has_edge(*e)
    ]
    if n_noise > len(candidates):
        raise ValueError(
            f"need {n_noise} noise edges but only {len(candidates)} intra-side "
            f"pairs available"
        )

    chosen = rng.choice(len(candidates), size=n_noise, replace=False)
    G.add_edges_from(candidates[i] for i in chosen)
    return G


def make_erdos_renyi(n, p, seed=None):
    """Erdos-Renyi G(n, p). No planted bipartite structure."""
    return nx.erdos_renyi_graph(n, p, seed=seed)


def make_complete(n):
    """Complete graph K_n. No planted bipartite structure."""
    return nx.complete_graph(n)


def make_disjoint_trap(n, dense_p, bip_size=10, seed=None):
    """Tiny complete-bipartite component plus a huge dense ER component.

    The bipartite piece forces lambda_min = -1 (its normalized adjacency has
    eigenvalue -1); the dense piece (lambda_min near 0) does not compete, so the
    smallest eigenvector localizes on the tiny piece. Sign rounding then leaves
    the huge component -- which holds almost all the edges -- essentially uncut.
    Disconnected on purpose: this is the connectivity caveat of the bipartite
    theorem. nx.disjoint_union relabels nodes 0..n-1 contiguously, so x[u]
    indexing and the adjacency row order stay valid.
    """
    half = bip_size // 2
    bip = nx.complete_bipartite_graph(half, bip_size - half)
    dense = make_erdos_renyi(n - bip_size, dense_p, seed)
    return nx.disjoint_union(bip, dense)


def get_normalized_adjacency(G):
    """Normalized adjacency M = D^{-1/2} A D^{-1/2} as a CSR matrix.

    Isolated vertices (degree 0) contribute zero rows/columns.
    """
    A = nx.to_scipy_sparse_array(G, format="csr", dtype=float)
    deg = np.asarray(A.sum(axis=1)).ravel()
    with np.errstate(divide="ignore"):
        d_inv_sqrt = np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0)
    D = sp.diags(d_inv_sqrt)
    return (D @ A @ D).tocsr()
