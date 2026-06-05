"""Figures and comparison tables for the spectral vs random Max-Cut study.

Figure 1 (plot_cut_vs_noise) is the main noise result; Figure 2
(plot_lambda_vs_noise) ties it back to the theory; Figure 3
(plot_cut_vs_er_density) shows the dense non-planted case. Table 1 summarizes
the graph families. save_all_figures writes figures (PDF + PNG) and the table
(CSV) to an output directory.

Consumes the DataFrames produced by experiments.py (REQUIRED_COLUMNS schema).
"""

import os

import matplotlib

matplotlib.use("Agg")  # headless: render to files, never to a screen
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# cut-fraction columns shared by Figure 1 and the table, with display labels.
_ALGO_COLUMNS = {
    "random_cut_frac": "Random cut",
    "spectral_sign_frac": "Spectral sign",
    "threshold_frac": "Threshold spectral",
}


def _agg_by_eta(noisy_df, column):
    """Mean and std of `column` grouped by eta, sorted by eta ascending."""
    grouped = noisy_df.groupby("eta")[column]
    stats = grouped.agg(["mean", "std"]).sort_index()
    return stats.index.to_numpy(), stats["mean"].to_numpy(), stats["std"].to_numpy()


def _agg_by_p(df, column):
    """Mean and std of `column` grouped by p, sorted by p ascending."""
    grouped = df.groupby("p")[column]
    stats = grouped.agg(["mean", "std"]).sort_index()
    return stats.index.to_numpy(), stats["mean"].to_numpy(), stats["std"].to_numpy()


def _agg_by_n(df, family, column):
    """Mean and std of `column` for one graph_family, grouped by n ascending."""
    sub = df[df["graph_family"] == family]
    stats = sub.groupby("n")[column].agg(["mean", "std"]).sort_index()
    return stats.index.to_numpy(), stats["mean"].to_numpy(), stats["std"].to_numpy()


# n-sweep families with display labels (shared by Figure 4 and Figure 5).
_N_SWEEP_FAMILIES = {
    "n_sweep_er": "Dense ER (p=0.5)",
    "n_sweep_complete": "Complete $K_n$",
}


def plot_cut_vs_noise(noisy_df, out_path=None):
    """Figure 1: mean cut fraction vs noise eta for all three algorithms.

    Each curve has a shaded +/-1 std band. A dashed line at 0.5 marks the random
    baseline. Returns the Figure.
    """
    fig, ax = plt.subplots(figsize=(7, 5))
    for column, label in _ALGO_COLUMNS.items():
        eta, mean, std = _agg_by_eta(noisy_df, column)
        line, = ax.plot(eta, mean, marker="o", label=label)
        ax.fill_between(eta, mean - std, mean + std, color=line.get_color(), alpha=0.2)

    ax.axhline(0.5, linestyle="--", color="gray", label="random baseline (0.5)")
    ax.set_xlabel(r"noise level $\eta$")
    ax.set_ylabel("mean cut fraction")
    ax.set_title("Cut fraction vs noise")
    ax.legend()
    fig.tight_layout()
    if out_path is not None:
        fig.savefig(out_path)
    return fig


def plot_cut_vs_er_density(er_density_df, out_path=None):
    """Figure 3: mean cut fraction vs ER density p for all three algorithms."""
    fig, ax = plt.subplots(figsize=(7, 5))
    for column, label in _ALGO_COLUMNS.items():
        p, mean, std = _agg_by_p(er_density_df, column)
        line, = ax.plot(p, mean, marker="o", label=label)
        ax.fill_between(p, mean - std, mean + std, color=line.get_color(), alpha=0.2)

    ax.axhline(0.5, linestyle="--", color="gray", label="random baseline (0.5)")
    ax.set_xlabel(r"Erdos-Renyi density $p$")
    ax.set_ylabel("mean cut fraction")
    ax.set_title("Cut fraction vs ER density")
    ax.legend()
    fig.tight_layout()
    if out_path is not None:
        fig.savefig(out_path)
    return fig


def plot_cut_vs_n(n_sweep_df, out_path=None):
    """Figure 4: mean spectral-sign cut vs n for dense ER and complete graphs.

    Each family has a +/-1 std band; a dashed line at 0.5 marks the random
    baseline. As n grows the spectral cut decays toward 0.5 -- the failure is
    asymptotic, not an n=300 artifact. Returns the Figure.
    """
    fig, ax = plt.subplots(figsize=(7, 5))
    for family, label in _N_SWEEP_FAMILIES.items():
        n, mean, std = _agg_by_n(n_sweep_df, family, "spectral_sign_frac")
        line, = ax.plot(n, mean, marker="o", label=label)
        ax.fill_between(n, mean - std, mean + std, color=line.get_color(), alpha=0.2)

    ax.axhline(0.5, linestyle="--", color="gray", label="random baseline (0.5)")
    ax.set_xlabel("number of vertices $n$")
    ax.set_ylabel("mean spectral-sign cut fraction")
    ax.set_title("Spectral cut vs n (dense / complete)")
    ax.legend()
    fig.tight_layout()
    if out_path is not None:
        fig.savefig(out_path)
    return fig


def plot_lambda_vs_n(n_sweep_df, out_path=None):
    """Figure 5: mean lambda_min vs n for dense ER and complete graphs.

    A dashed line at 0 marks the no-structure reference. The complete family is
    overlaid with its exact -1/(n-1) curve. As n grows lambda_min rises toward 0,
    mirroring the cut decay in Figure 4. Returns the Figure.
    """
    fig, ax = plt.subplots(figsize=(7, 5))
    for family, label in _N_SWEEP_FAMILIES.items():
        n, mean, std = _agg_by_n(n_sweep_df, family, "lambda_min")
        line, = ax.plot(n, mean, marker="o", label=label)
        ax.fill_between(n, mean - std, mean + std, color=line.get_color(), alpha=0.2)
        if family == "n_sweep_complete":
            ax.plot(n, -1.0 / (n - 1), linestyle=":", color=line.get_color(),
                    label=r"$-1/(n-1)$ (exact)")

    ax.axhline(0.0, linestyle="--", color="gray", label="no-structure reference (0)")
    ax.set_xlabel("number of vertices $n$")
    ax.set_ylabel(r"mean $\lambda_{\min}$")
    ax.set_title(r"$\lambda_{\min}$ vs n (dense / complete)")
    ax.legend()
    fig.tight_layout()
    if out_path is not None:
        fig.savefig(out_path)
    return fig


def plot_lambda_vs_noise(noisy_df, out_path=None):
    """Figure 2: mean lambda_min vs noise eta, with a +/-1 std band.

    A dashed line at -1 marks the exact-bipartite reference. As eta increases,
    lambda_min rises toward 0, predicting spectral advantage loss. Returns the
    Figure.
    """
    eta, mean, std = _agg_by_eta(noisy_df, "lambda_min")

    fig, ax = plt.subplots(figsize=(7, 5))
    line, = ax.plot(eta, mean, marker="o", color="C3", label=r"$\lambda_{\min}(M)$")
    ax.fill_between(eta, mean - std, mean + std, color=line.get_color(), alpha=0.2)
    ax.axhline(-1.0, linestyle="--", color="gray", label="bipartite reference (-1)")
    ax.set_xlabel(r"noise level $\eta$")
    ax.set_ylabel(r"mean $\lambda_{\min}$")
    ax.set_title(r"$\lambda_{\min}$ vs noise")
    ax.legend()
    fig.tight_layout()
    if out_path is not None:
        fig.savefig(out_path)
    return fig


def _mean_std_cell(series):
    """Format a numeric column as 'mean +/- std' with 3 decimals."""
    return f"{series.mean():.3f} ± {series.std():.3f}"


def _row_from_df(df):
    """One table row (the four metric cells) from a single-family DataFrame."""
    row = {label: _mean_std_cell(df[col]) for col, label in _ALGO_COLUMNS.items()}
    row["lambda_min"] = _mean_std_cell(df["lambda_min"])
    return row


def make_comparison_table(bipartite_df, noisy_df, er_df, complete_df=None,
                          disjoint_trap_df=None):
    """Table 1: mean +/- std per family for the three algorithms and lambda_min.

    Rows: Bipartite | Noisy bipartite eta=0.2 | Erdos-Renyi, plus Complete graph
    and Disjoint trap when provided. The disjoint-trap row is the striking case:
    lambda_min ~ -1 yet the spectral cut is no better than random. The noisy row
    is the eta=0.2 slice of noisy_df. Returns a DataFrame indexed by row label.
    """
    noisy_02 = noisy_df[np.isclose(noisy_df["eta"], 0.2)]
    rows = {
        "Bipartite": _row_from_df(bipartite_df),
        "Noisy bipartite eta=0.2": _row_from_df(noisy_02),
        "Erdos-Renyi p=0.05": _row_from_df(er_df),
    }
    if complete_df is not None:
        rows["Complete graph"] = _row_from_df(complete_df)
    if disjoint_trap_df is not None:
        rows["Disjoint trap"] = _row_from_df(disjoint_trap_df)
    table = pd.DataFrame(rows).T
    table.columns = ["Random cut", "Spectral sign", "Threshold spectral", "lambda_min"]
    return table


def save_all_figures(results, out_dir="figures/"):
    """Write figures (PDF + PNG) and the comparison table (CSV) to out_dir.

    `results` is the dict from collect_all_results.
    """
    os.makedirs(out_dir, exist_ok=True)
    noisy_df = results["noisy"]

    figures = [
        ("figure1_cut_vs_noise", plot_cut_vs_noise(noisy_df)),
        ("figure2_lambda_vs_noise", plot_lambda_vs_noise(noisy_df)),
    ]
    if "er_density" in results:
        figures.append(
            ("figure3_cut_vs_er_density", plot_cut_vs_er_density(results["er_density"]))
        )
    if "n_sweep" in results:
        figures.append(("figure4_cut_vs_n", plot_cut_vs_n(results["n_sweep"])))
        figures.append(("figure5_lambda_vs_n", plot_lambda_vs_n(results["n_sweep"])))

    for name, fig in figures:
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"{name}.{ext}"))
        plt.close(fig)

    table = make_comparison_table(
        results["bipartite"], noisy_df, results["er"], results.get("complete"),
        results.get("disjoint_trap"),
    )
    table.to_csv(os.path.join(out_dir, "table1_comparison.csv"))
    return table
