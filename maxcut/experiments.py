"""Experiment runners for the spectral vs random Max-Cut comparison.

Every trial is one row obeying REQUIRED_COLUMNS; each runner validates its
DataFrame and saves a CSV to results/ before returning.

Run from the project root:  python maxcut/experiments.py
(the script's own directory is on sys.path for the bare imports, and results/ is
resolved relative to the project root).
"""

import os

import numpy as np
import pandas as pd

from graphs import (
    make_bipartite,
    make_noisy_bipartite,
    make_erdos_renyi,
    make_complete,
    make_disjoint_trap,
)
from algorithms import random_cut, _get_smallest_eigenvector, _sweep_thresholds
from metrics import cut_fraction, bad_edge_fraction, measure_runtime

N = 300
P = 0.05
ETA_VALUES = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.0]
ER_DENSITY_P_VALUES = [0.05, 0.1, 0.2, 0.5, 0.9]
N_SEEDS = 20

# Disjoint-union trap: tiny bipartite piece + huge dense ER piece.
DISJOINT_DENSE_P = 0.5
DISJOINT_BIP_SIZE = 10

# n-sweep (dense ER + complete): fewer seeds at large n since the threshold
# sweep is O(n)*O(m) in pure Python and n=600 dense is the slow point.
N_SWEEP_VALUES = [100, 200, 300, 600]
N_SWEEP_SEEDS = {100: 20, 200: 20, 300: 20, 600: 5}
N_SWEEP_DENSE_P = 0.5

REQUIRED_COLUMNS = {
    # --- Context ---
    "graph_family": str,
    "eta": float,
    "p": float,
    "seed": int,
    "n": int,
    "m": int,
    # --- Algorithm outputs ---
    "random_cut_frac": float,
    "spectral_sign_frac": float,
    "threshold_frac": float,
    # --- Spectral diagnostics ---
    "lambda_min": float,
    # --- Threshold diagnostics ---
    "best_threshold_t": float,
    "vertices_assigned": float,
    "bad_edge_frac": float,
    # --- Runtime (seconds) ---
    "runtime_spectral": float,
    "runtime_random": float,
}


def _validate_df(df: pd.DataFrame) -> None:
    missing = set(REQUIRED_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"Experiment DataFrame missing columns: {missing}")


def _save_df(df: pd.DataFrame, path: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)


def _run_single_trial(graph_family, G, eta, p, seed) -> dict:
    """Run all three algorithms on G, return one row matching REQUIRED_COLUMNS."""
    n = G.number_of_nodes()
    m = G.number_of_edges()

    # Random cut: single trial, timed.
    x_rand, runtime_random = measure_runtime(random_cut, G, seed)
    random_cut_frac = cut_fraction(G, x_rand)

    # Eigenvector computed once and timed; reused for sign and threshold.
    (lambda_min, v), runtime_spectral = measure_runtime(_get_smallest_eigenvector, G)

    # Spectral sign cut.
    x_sign = np.where(v >= 0, 1, -1)
    spectral_sign_frac = cut_fraction(G, x_sign)

    # Threshold cut + diagnostics at the best threshold.
    x_thr, best_t, partial = _sweep_thresholds(G, v, seed)
    threshold_frac = cut_fraction(G, x_thr)
    vertices_assigned = float(np.count_nonzero(partial)) / n
    bad_edge_frac = bad_edge_fraction(G, partial)

    return {
        "graph_family": graph_family,
        "eta": float(eta),
        "p": float(p),
        "seed": int(seed),
        "n": int(n),
        "m": int(m),
        "random_cut_frac": float(random_cut_frac),
        "spectral_sign_frac": float(spectral_sign_frac),
        "threshold_frac": float(threshold_frac),
        "lambda_min": float(lambda_min),
        "best_threshold_t": float(best_t),
        "vertices_assigned": float(vertices_assigned),
        "bad_edge_frac": float(bad_edge_frac),
        "runtime_spectral": float(runtime_spectral),
        "runtime_random": float(runtime_random),
    }


def run_experiment_bipartite(n, p, n_seeds) -> pd.DataFrame:
    rows = [
        _run_single_trial("bipartite", make_bipartite(n, p, seed), 0.0, p, seed)
        for seed in range(n_seeds)
    ]
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/bipartite.csv")
    return df


def run_experiment_noisy(n, p, eta_values, n_seeds) -> pd.DataFrame:
    """The main experiment: spectral advantage should shrink as eta grows."""
    rows = []
    for eta in eta_values:
        for seed in range(n_seeds):
            G = make_noisy_bipartite(n, p, eta, seed)
            rows.append(_run_single_trial("noisy", G, eta, p, seed))
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/noisy.csv")
    return df


def run_experiment_er(n, p, n_seeds) -> pd.DataFrame:
    """Sparse non-planted comparison; spectral may exploit fluctuations."""
    rows = [
        _run_single_trial("er", make_erdos_renyi(n, p, seed), 0.0, p, seed)
        for seed in range(n_seeds)
    ]
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/er.csv")
    return df


def run_experiment_complete(n, n_seeds) -> pd.DataFrame:
    """Complete graph failure case: lambda_min = -1/(n-1), close to 0."""
    rows = [
        _run_single_trial("complete", make_complete(n), 0.0, 1.0, seed)
        for seed in range(n_seeds)
    ]
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/complete.csv")
    return df


def run_experiment_er_density_sweep(n, p_values, n_seeds) -> pd.DataFrame:
    """Dense ER sweep: spectral advantage should shrink as p increases."""
    rows = []
    for p_value in p_values:
        for seed in range(n_seeds):
            G = make_erdos_renyi(n, p_value, seed)
            rows.append(_run_single_trial("er_density", G, 0.0, p_value, seed))
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/er_density.csv")
    return df


def run_experiment_disjoint_trap(n, dense_p, n_seeds, bip_size=DISJOINT_BIP_SIZE) -> pd.DataFrame:
    """Localization trap: lambda_min = -1 (tiny bipartite piece) yet the dense
    piece holding almost all edges is left uncut by sign rounding."""
    rows = [
        _run_single_trial(
            "disjoint_trap",
            make_disjoint_trap(n, dense_p, bip_size, seed),
            0.0,
            dense_p,
            seed,
        )
        for seed in range(n_seeds)
    ]
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/disjoint_trap.csv")
    return df


def run_experiment_n_sweep(n_values, seeds_map, dense_p) -> pd.DataFrame:
    """Vary n at fixed density for dense ER and complete graphs.

    Confirms the spectral failure is asymptotic (lambda_min -> 0, spectral cut
    -> 0.5 as n grows), not an artifact of n=300. Both families share one CSV;
    graph_family distinguishes them. Fewer seeds at large n via seeds_map.
    """
    rows = []
    for nv in n_values:
        for seed in range(seeds_map[nv]):
            rows.append(
                _run_single_trial(
                    "n_sweep_er", make_erdos_renyi(nv, dense_p, seed), 0.0, dense_p, seed
                )
            )
            rows.append(
                _run_single_trial(
                    "n_sweep_complete", make_complete(nv), 0.0, 1.0, seed
                )
            )
    df = pd.DataFrame(rows)
    _validate_df(df)
    _save_df(df, "results/n_sweep.csv")
    return df


def collect_all_results(
    n,
    p,
    eta_values,
    n_seeds,
    er_density_p_values=ER_DENSITY_P_VALUES,
    disjoint_dense_p=DISJOINT_DENSE_P,
    n_sweep_values=N_SWEEP_VALUES,
    n_sweep_seeds=N_SWEEP_SEEDS,
    n_sweep_dense_p=N_SWEEP_DENSE_P,
) -> dict:
    return {
        "bipartite": run_experiment_bipartite(n, p, n_seeds),
        "noisy": run_experiment_noisy(n, p, eta_values, n_seeds),
        "er": run_experiment_er(n, p, n_seeds),
        "complete": run_experiment_complete(n, n_seeds),
        "er_density": run_experiment_er_density_sweep(n, er_density_p_values, n_seeds),
        "disjoint_trap": run_experiment_disjoint_trap(n, disjoint_dense_p, n_seeds),
        "n_sweep": run_experiment_n_sweep(n_sweep_values, n_sweep_seeds, n_sweep_dense_p),
    }


if __name__ == "__main__":
    collect_all_results(N, P, ETA_VALUES, N_SEEDS)
