# Experimental Procedure: Spectral vs Random Cuts for Max-Cut

This document explains everything that was implemented and measured in this
study, the parameters used, the results obtained, and how each parameter affects
those results. It is written to be a complete reference for writing the report.

---

## 1. Research Question

> Does the spectral algorithm beat a random cut for Max-Cut, and under what graph
> conditions?

Three algorithms are compared on one metric (the **cut fraction**) across several
graph families. A single spectral quantity, the smallest eigenvalue **λ_min** of
the normalized adjacency matrix, is used to predict when the spectral algorithm
wins or fails.

The central prediction:

| λ_min | Graph structure | Spectral outcome |
|---|---|---|
| ≈ −1 | nearly bipartite | spectral cuts ≈ 100% |
| between −1 and 0 | partial structure | spectral beats 0.5 by a shrinking margin |
| ≈ 0 | no usable structure | spectral ≈ random ≈ 0.5 |

---

## 2. Mathematical Background

**Cut objective and fraction.** For a ±1 assignment `x`, an edge `(i, j)` is cut
when `x_i ≠ x_j`. The cut fraction is

```
cut_fraction(G, x) = |{(i, j) ∈ E : x_i ≠ x_j}| / |E|
```

**Random cut (baseline).** If each vertex is ±1 independently with probability
1/2, each edge is cut with probability 1/2, so

```
E[cut] = Σ_{(i,j)∈E} Pr[x_i ≠ x_j] = m / 2   ⟹   E[cut_fraction] = 0.5
```

This is why random cut sits at ≈ 0.5 in every experiment, regardless of graph
structure.

**Normalized adjacency.** `M = D^{−1/2} A D^{−1/2}`, where `A` is the adjacency
matrix and `D` the degree diagonal. For a `d`-regular graph this is `A / d`. All
eigenvalues of `M` lie in `[−1, 1]`.

**Key identity (links λ_min to the cut).**

```
Σ_{(i,j)∈E} (v_i + v_j)² = d (1 + λ_min) ‖v‖²        (d-regular case)
```

When `λ_min ≈ −1`, the right side ≈ 0, forcing `v_i ≈ −v_j` on most edges. Sign
rounding then places the two endpoints of most edges on opposite sides, cutting
them.

**Bipartite theorem.** For a **connected** graph with at least one edge:

```
G bipartite  ⟺  λ_min(M) = −1  ⟺  eigenvector v has v_i = −v_j on every edge
             ⟺  sign rounding cuts every edge (cut fraction = 1.0)
```

The connectivity requirement matters: the disjoint-trap experiment (Section 6.6)
shows a graph with λ_min = −1 where sign rounding still fails, because the graph
is disconnected and the eigenvector localizes on one component.

---

## 3. How to Run

From the project root `/Users/seoyeonpark/Documents/advalg`:

```bash
python3 maxcut/experiments.py          # runs all experiments, writes results/*.csv
```

The notebook `maxcut/analysis.ipynb` loads the CSVs (or regenerates them),
produces the figures and the comparison table, and runs the adversarial demo.
Execute it headless with:

```bash
python3 -m nbconvert --to notebook --execute --inplace maxcut/analysis.ipynb
```

Full run time was ≈ 6 min 47 s, dominated by the dense `n = 600` graphs in the
n-sweep (the threshold sweep is O(n)·O(m) in pure Python).

### File structure

```
maxcut/
├── graphs.py       # graph generators + normalized adjacency
├── algorithms.py   # random cut, spectral sign cut, threshold spectral cut
├── metrics.py      # cut fraction, λ_min, bad-edge fraction, runtime
├── experiments.py  # experiment runners + data contract
├── plots.py        # Figures 1–5, Table 1
├── analysis.ipynb  # orchestration notebook
results/            # one CSV per experiment family
figures/            # PDF + PNG figures, table1_comparison.csv
```

---

## 4. Implementation

### 4.1 `graphs.py` — graph generators

All graphs are unweighted with integer nodes `0..n−1`.

- **`make_bipartite(n, p, seed)`** — Splits vertices into `L = 0..n//2−1` and
  `R = n//2..n−1`. Adds each cross edge `(u∈L, v∈R)` independently with
  probability `p`. No intra-side edges, so **every** edge crosses the partition.
  This is the clean "spectral wins" case.

- **`make_noisy_bipartite(n, p, eta, seed)`** — Starts from `make_bipartite`,
  counts its `m` edges, then adds exactly `floor(eta · m)` **intra-side** edges
  drawn uniformly without replacement from `L×L ∪ R×R` (no self-loops, no
  duplicates). The noise edges are the ones a good cut *cannot* satisfy while
  respecting the bipartition. `eta = 0` reproduces `make_bipartite` exactly;
  `eta = 1` adds as many noise edges as there were signal edges.

- **`make_erdos_renyi(n, p, seed)`** — `nx.erdos_renyi_graph(n, p)`. No planted
  bipartite structure. Used both as a sparse non-planted baseline (`p = 0.05`)
  and in a density sweep.

- **`make_complete(n)`** — `K_n`. Every pair connected; `m = n(n−1)/2`. A
  structureless worst case for spectral rounding.

- **`make_disjoint_trap(n, dense_p, bip_size, seed)`** — A tiny
  complete-bipartite component `K_{bip_size/2, bip_size/2}` disjoint-unioned with
  a large dense ER component `ER(n − bip_size, dense_p)`. The tiny piece forces
  the global λ_min to −1, but it holds only a handful of edges. Deliberately
  disconnected to expose the connectivity caveat of the bipartite theorem.

- **`get_normalized_adjacency(G)`** — Builds sparse `A`, computes
  `D^{−1/2}` (zero for isolated vertices), returns `M = D^{−1/2} A D^{−1/2}` as a
  CSR matrix.

### 4.2 `algorithms.py` — the three algorithms

- **`random_cut(G, seed)`** — One assignment, each vertex ±1 with equal
  probability via a seeded RNG. Defined as a **single trial** — no best-of-k.
  Averaging happens across seeds in the experiment loop, never inside the
  algorithm. (Best-of-k would inflate the baseline above the theoretical 0.5.)

- **`spectral_sign_cut(G)`** — Computes the smallest-algebraic eigenvector `v` of
  `M`, returns `x_i = +1 if v_i ≥ 0 else −1`, plus λ_min.

- **`threshold_spectral_cut(G, seed)`** — Uses the same `v`, but sweeps a
  confidence threshold `t` over `sorted(|v|)`. For each `t`: assign `v_i > t → +1`,
  `v_i < −t → −1`, leave the rest unassigned, then fill the unassigned entries
  randomly. Keep the `t` that maximizes the cut fraction. The candidate set is
  **seeded with the plain sign cut** (`t = 0`, all vertices assigned), so this
  method is mathematically guaranteed to satisfy `threshold_frac ≥
  spectral_sign_frac` within a trial; a positive `t` wins only if it strictly
  beats sign rounding.

- **`_get_smallest_eigenvector(G)`** — Computes the smallest **algebraic**
  eigenvalue using **shift-invert**: `eigsh(M, k=1, sigma=-2.0)`. Anchoring at
  −2 (below the spectrum, since eigenvalues live in `[−1, 1]`) reliably returns
  the most-negative eigenvalue. Using `which='SM'` would return the smallest
  **magnitude** eigenvalue (near 0) instead — a silent correctness bug.

### 4.3 `metrics.py`

- **`cut_fraction(G, x)`** — Counts cut edges, divides by `m`; returns 0.0 for an
  edgeless graph.
- **`get_lambda_min(G)`** — Thin wrapper around `_get_smallest_eigenvector` so
  the eigensolver lives in one place.
- **`bad_edge_fraction(G, y)`** — Quality of a *partial* assignment `y ∈
  {−1, 0, +1}`: among edges incident to the assigned set `S = {i : y_i ≠ 0}`, the
  fraction that are "bad" (both endpoints in `S` on the same side, or exactly one
  endpoint in `S`). A diagnostic for the threshold method.
- **`measure_runtime(func, *args)`** — Times a call with `perf_counter`, returns
  `(result, elapsed_seconds)`.

### 4.4 `experiments.py` — runners and the data contract

Every trial produces one row obeying a fixed schema (`REQUIRED_COLUMNS`, 15
columns: context `graph_family, eta, p, seed, n, m`; outputs `random_cut_frac,
spectral_sign_frac, threshold_frac`; diagnostics `lambda_min, best_threshold_t,
vertices_assigned, bad_edge_frac`; runtimes `runtime_spectral, runtime_random`).
A single helper `_run_single_trial(graph_family, G, eta, p, seed)` runs all three
algorithms, **computing the eigenvector once and sharing it** between the sign and
threshold cuts. Each runner validates the DataFrame (`_validate_df`) and saves a
CSV before returning. The seed drives both graph generation and algorithm
randomness, so every row is reproducible.

### 4.5 `plots.py`

Aggregation helpers group by `eta`, `p`, or `n` and return mean ± std. Produces
Figures 1–5 (each with a ±1 std shaded band) and Table 1, all written as PDF +
PNG (figures) and CSV (table) by `save_all_figures`.

---

## 5. Global Parameters

| Parameter | Value | Meaning / effect |
|---|---|---|
| `N` | 300 | Vertices in the main experiments. Large enough for stable spectra, small enough to run fast. |
| `P` | 0.05 | Edge probability for bipartite / sparse ER. Sets density: mean degree ≈ `p·(n/... )`; ER mean degree ≈ `p(n−1) ≈ 15`. |
| `ETA_VALUES` | 0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.0 | Noise levels for the main noisy experiment. |
| `N_SEEDS` | 20 | Trials per configuration. Averaging suppresses per-graph variance; std reported as the band. |
| `ER_DENSITY_P_VALUES` | 0.05, 0.1, 0.2, 0.5, 0.9 | Density sweep for ER. |
| `DISJOINT_DENSE_P` | 0.5 | Density of the large component in the trap. |
| `DISJOINT_BIP_SIZE` | 10 | Size of the tiny bipartite piece (`K_{5,5}`). |
| `N_SWEEP_VALUES` | 100, 200, 300, 600 | Vertex counts for the asymptotic check. |
| `N_SWEEP_SEEDS` | {100:20, 200:20, 300:20, 600:5} | Fewer seeds at `n = 600` because dense graphs are the run-time bottleneck. |
| `N_SWEEP_DENSE_P` | 0.5 | Fixed ER density while `n` varies. |

All reported values are **mean ± std over the seeds**.

---

## 6. Experiments and Results

Each subsection states the purpose, parameters, the result (with actual numbers),
and how the parameters drive the outcome.

### 6.1 Bipartite — the win case

**Purpose.** Confirm the upper bound: on a clean bipartite graph spectral should
cut ≈ 100%. Also a correctness gate — if the eigensolver were misconfigured,
λ_min would be near 0 instead of −1.

**Parameters.** `n = 300`, `p = 0.05`, 20 seeds.

**Result.**

| Metric | Value |
|---|---|
| Random cut | 0.497 ± 0.014 |
| Spectral sign | **1.000 ± 0.000** |
| Threshold spectral | 1.000 ± 0.000 |
| λ_min | −1.000 ± 0.000 |
| edges `m` | ≈ 1124 |

**Interpretation.** Every edge crosses `L`/`R`. Bipartite + connected ⟹ λ_min =
−1 ⟹ the eigenvector is +c on one side, −c on the other ⟹ sign rounding puts all
of `L` on +1 and all of `R` on −1 ⟹ all edges cut ⟹ 1.0. This is the source of
the "how am I getting 100%?" result — it is correct and expected, not a bug.
Random stays at 0.5, confirming the baseline.

**Parameter effect.** Increasing `p` only adds more cross edges; it does not
change the structure, so the cut stays 1.0 and λ_min stays −1 (just with smaller
variance). `p` only needs to be large enough to keep the graph connected.

### 6.2 Noisy bipartite — the main experiment

**Purpose.** Show the spectral advantage shrinking as bipartite structure is
corrupted with intra-side noise edges. This is Figures 1 and 2.

**Parameters.** `n = 300`, `p = 0.05`, `eta ∈ {0, 0.05, 0.1, 0.2, 0.4, 0.8,
1.0}`, 20 seeds each.

**Result.**

| eta | edges `m` | Random | Spectral sign | Threshold | λ_min |
|---|---|---|---|---|---|
| 0.00 | 1124 | 0.497 | 1.000 | 1.000 | −1.000 |
| 0.05 | 1180 | 0.498 | 0.953 | 0.953 | −0.931 |
| 0.10 | 1236 | 0.497 | 0.910 | 0.910 | −0.866 |
| 0.20 | 1349 | 0.496 | 0.835 | 0.836 | −0.759 |
| 0.40 | 1574 | 0.495 | 0.724 | 0.727 | −0.603 |
| 0.80 | 2024 | 0.498 | 0.668 | 0.671 | −0.510 |
| 1.00 | 2249 | 0.497 | 0.659 | 0.662 | −0.484 |

(std ≤ 0.014 throughout.)

**Interpretation.** As `eta` rises, λ_min climbs monotonically from −1 toward
≈ −0.48, and the spectral cut falls from 1.0 toward ≈ 0.66 — exactly the
behaviour the key identity predicts: weaker `|λ_min|` means the eigenvector can no
longer keep `v_i ≈ −v_j` on every edge. Spectral still beats random (0.5) at
every noise level tested, but the **margin** shrinks from +0.50 to +0.16. λ_min
is the leading indicator: Figure 2 (λ_min vs eta) mirrors Figure 1 (cut vs eta).

**Parameter effect.** `eta` is the independent variable — it directly sets how
many unsatisfiable edges are injected. Threshold barely beats sign here (≤ 0.003)
because the noisy eigenvector has few near-zero coordinates to exploit.

### 6.3 Erdős–Rényi (sparse, p = 0.05) — non-planted baseline

**Purpose.** A graph with **no** planted bipartite structure. Tests whether
spectral can still extract value from random fluctuations.

**Parameters.** `n = 300`, `p = 0.05`, 20 seeds.

**Result.**

| Metric | Value |
|---|---|
| Random cut | 0.496 ± 0.010 |
| Spectral sign | 0.660 ± 0.005 |
| Threshold spectral | 0.663 ± 0.005 |
| λ_min | −0.484 ± 0.007 |
| edges `m` | ≈ 2245 |

**Interpretation.** Even with no planted structure, λ_min is clearly negative
(≈ −0.48), and spectral cuts ≈ 0.66 — well above random. This is **not**
recovering a hidden partition; it is exploiting the random-matrix spectral edge.
For a sparse ER graph the bulk edge sits near `−2√(d̄−1)/d̄`, where mean degree
`d̄ = p(n−1) ≈ 15` gives ≈ −0.50, matching the observed −0.48. So sparse ER
should be read as a non-planted comparison that spectral can still partly exploit,
not a clean failure.

**Parameter effect.** The advantage here is entirely a function of *sparsity*:
small mean degree ⟹ more negative bulk edge ⟹ larger spectral advantage. The next
experiment varies density to make this precise.

### 6.4 ER density sweep — Figure 3

**Purpose.** Show the spectral advantage on ER vanishing as the graph gets
denser at fixed `n`.

**Parameters.** `n = 300`, `p ∈ {0.05, 0.1, 0.2, 0.5, 0.9}`, 20 seeds each.

**Result.**

| p | edges `m` | Random | Spectral sign | Threshold | λ_min |
|---|---|---|---|---|---|
| 0.05 | 2245 | 0.496 | 0.660 | 0.663 | −0.484 |
| 0.10 | 4482 | 0.500 | 0.611 | 0.613 | −0.340 |
| 0.20 | 8974 | 0.501 | 0.575 | 0.576 | −0.230 |
| 0.50 | 22477 | 0.501 | 0.538 | 0.539 | −0.117 |
| 0.90 | 40364 | 0.500 | 0.512 | 0.513 | −0.042 |

**Interpretation.** As `p` grows, mean degree grows, the bulk spectral edge
`−2√(d̄−1)/d̄` rises toward 0, λ_min rises toward 0, and the spectral cut collapses
toward 0.5. The fluctuation-driven advantage of sparse ER disappears with
density.

**Parameter effect.** `p` is the knob: denser ⟹ smaller `|λ_min|` ⟹ smaller
advantage. The trend is monotone and matches the random-matrix prediction.

### 6.5 Complete graph K_n — structureless worst case

**Purpose.** A graph with maximal symmetry and no structure to exploit.

**Parameters.** `n = 300`, 20 seeds (the graph is deterministic; seeds only vary
the random cut and the eigensolver's tie-breaking).

**Result.**

| Metric | Value |
|---|---|
| Random cut | 0.500 ± 0.003 |
| Spectral sign | **0.463 ± 0.051** |
| Threshold spectral | 0.501 ± 0.002 |
| λ_min | −0.003 ± 0.000 |
| edges `m` | 44850 |

**Interpretation.** `M = (J − I)/(n−1)` has eigenvalue +1 (all-ones) and
**−1/(n−1)** on the entire `(n−1)`-dimensional zero-sum subspace. So λ_min =
−1/299 ≈ −0.003 — essentially 0, no structure. Because that smallest eigenspace
is hugely **degenerate**, `eigsh` returns an arbitrary vector from it, and sign
rounding of an arbitrary zero-sum vector gives a cut near 0.5 with high variance —
here a mean of 0.463, occasionally **below** random. Threshold rounding avoids the
worst case by optimizing over `t`, landing at ≈ 0.501.

**Adversarial note (analytic, not a CSV).** Pick the zero-sum eigenvector
`v = (n−1, −1, −1, …, −1)`. Sign rounding puts one vertex on +1 and the other
`n−1` on −1, cutting only the `n−1` edges at that vertex out of `n(n−1)/2` — a cut
fraction of **2/n** (= 0.0067 at `n = 300`). This is verified numerically in the
notebook and explains why the degenerate eigenspace makes the sign cut fragile.

**Parameter effect.** λ_min = −1/(n−1) → 0 as `n` grows, so larger `n` makes the
complete graph even more structureless (confirmed in the n-sweep).

### 6.6 Disjoint-union trap — λ_min = −1 yet no advantage

**Purpose.** Demonstrate that **λ_min = −1 is necessary but not sufficient** — the
bipartite theorem needs *connectivity*. A disconnected graph can have λ_min = −1
while the eigenvector localizes on a tiny component.

**Parameters.** `n = 300`, tiny piece `K_{5,5}` (`bip_size = 10`), large piece
`ER(290, 0.5)`, 20 seeds.

**Result.**

| Metric | Value |
|---|---|
| Random cut | 0.499 ± 0.004 |
| Spectral sign | **0.452 ± 0.074** |
| Threshold spectral | 0.507 ± 0.003 |
| λ_min | **−1.000 ± 0.000** |
| vertices assigned at best t | 0.172 ± 0.181 |
| edges `m` | ≈ 21029 |

**Interpretation.** The `K_{5,5}` piece (25 edges, λ_min = −1) dominates the
spectrum, so the global λ_min is exactly −1. But the smallest eigenvector is
**supported only on those 10 vertices** — it is (up to floating-point noise)
exactly zero on the ≈ 21000-edge dense block. Sign rounding therefore assigns the
huge component based on ~1e−15 numerical noise, i.e. essentially random signs, so
the dense block (> 99% of edges) is split randomly and the overall cut is ≈ 0.45,
**no better than random** despite λ_min = −1. Threshold rounding recovers ≈ 0.5
because at a positive `t` the dense block's near-zero coordinates fall in the
unassigned band and get random-completed.

The honest headline: **λ_min = −1 yet spectral ≈ random.** (Not "catastrophically
below random" — the localization produces random, not adversarial, signs on the
bulk.) This is the cleanest demonstration that the bipartite theorem's
connectivity hypothesis is essential.

**Parameter effect.** The smaller `bip_size` is relative to `n`, the more
extreme the localization — the eigenvector ignores a larger and larger fraction
of the edges. `dense_p` controls how many edges the ignored component holds.

### 6.7 n-sweep — the failure is asymptotic (Figures 4 and 5)

**Purpose.** Confirm that the dense-ER and complete-graph failures are
**asymptotic** (they get worse as `n → ∞`), not artifacts of `n = 300`.

**Parameters.** `n ∈ {100, 200, 300, 600}`; dense ER at `p = 0.5` and complete
`K_n`; seeds {100:20, 200:20, 300:20, 600:5}.

**Result — dense ER (p = 0.5).**

| n | edges `m` | Spectral sign | Threshold | λ_min |
|---|---|---|---|---|
| 100 | 2481 | 0.564 | 0.567 | −0.201 |
| 200 | 9982 | 0.547 | 0.548 | −0.143 |
| 300 | 22477 | 0.538 | 0.539 | −0.117 |
| 600 | 89903 | 0.526 | 0.527 | −0.082 |

**Result — complete K_n.**

| n | edges `m` | Spectral sign | Threshold | λ_min |
|---|---|---|---|---|
| 100 | 4950 | 0.459 | 0.504 | −0.010 |
| 200 | 19900 | 0.468 | 0.502 | −0.005 |
| 300 | 44850 | 0.474 | 0.501 | −0.003 |
| 600 | 179700 | 0.414 | 0.501 | −0.002 |

**Interpretation.** For dense ER at fixed `p`, mean degree `d̄ = p(n−1)` grows with
`n`, so the bulk edge `−2√(d̄−1)/d̄ → 0`: λ_min rises toward 0 and the spectral cut
decays toward 0.5 (Figures 4 and 5). For `K_n`, λ_min = −1/(n−1) matches the exact
analytic curve at every `n` (overlaid in Figure 5), and the sign cut stays near or
below 0.5 with large variance (the degenerate-eigenspace effect from 6.5), while
threshold holds at ≈ 0.5. Both families confirm the failure is structural and
worsens with scale.

**Parameter effect.** Holding `p` fixed and increasing `n` *increases* density
(degree grows), which is what drives λ_min → 0. To keep a constant spectral
advantage one would have to keep mean degree fixed (e.g. `p ∝ 1/n`), not `p`
fixed.

---

## 7. Summary Comparison (Table 1)

Means ± std, `n = 300`, 20 seeds (noisy row is the `eta = 0.2` slice).

| Family | Random cut | Spectral sign | Threshold spectral | λ_min |
|---|---|---|---|---|
| Bipartite | 0.497 ± 0.014 | 1.000 ± 0.000 | 1.000 ± 0.000 | −1.000 ± 0.000 |
| Noisy bipartite (η=0.2) | 0.496 ± 0.010 | 0.835 ± 0.002 | 0.836 ± 0.002 | −0.759 ± 0.008 |
| Erdős–Rényi (p=0.05) | 0.496 ± 0.010 | 0.660 ± 0.005 | 0.663 ± 0.005 | −0.484 ± 0.007 |
| Complete graph | 0.500 ± 0.003 | 0.463 ± 0.051 | 0.501 ± 0.002 | −0.003 ± 0.000 |
| Disjoint trap | 0.499 ± 0.004 | 0.452 ± 0.074 | 0.507 ± 0.003 | −1.000 ± 0.000 |

---

## 8. How Each Parameter Affects Results (consolidated)

- **`eta` (noise, noisy bipartite).** The primary driver. ↑ eta → injects
  unsatisfiable intra-side edges → λ_min ↑ toward 0 → spectral cut ↓ toward 0.5.
  Monotone; this is the headline trend (Figures 1–2).

- **`p` (density, ER).** ↑ p → mean degree ↑ → bulk spectral edge ↑ toward 0 →
  λ_min ↑ → spectral advantage ↓ (Figure 3). Sparse ER keeps a real
  fluctuation-driven advantage; dense ER loses it.

- **`n` (vertices) at fixed `p`.** Increases density, so behaves like ↑ p:
  λ_min → 0, spectral cut → 0.5. Proves the failure is asymptotic (Figures 4–5).

- **`n` for `K_n`.** λ_min = −1/(n−1) → 0; the graph becomes more structureless
  with scale.

- **`bip_size` / `dense_p` (disjoint trap).** Smaller bipartite piece ⟹ stronger
  eigenvector localization ⟹ more edges ignored by the sign cut.

- **`N_SEEDS`.** More seeds → tighter std bands, no change in means. 20 was
  enough for stable curves; 5 at `n = 600` traded variance for run time.

- **Random cut** is invariant to all structural parameters: it is ≈ 0.5
  everywhere by the linearity-of-expectation argument in Section 2.

---

## 9. Figures and Outputs

| Output | Content |
|---|---|
| Figure 1 (`figure1_cut_vs_noise`) | Cut fraction vs eta, all three algorithms + 0.5 line. Main result. |
| Figure 2 (`figure2_lambda_vs_noise`) | λ_min vs eta + −1 reference. Ties theory to Figure 1. |
| Figure 3 (`figure3_cut_vs_er_density`) | Cut fraction vs ER density `p`. |
| Figure 4 (`figure4_cut_vs_n`) | Spectral-sign cut vs `n` for dense ER and `K_n`. |
| Figure 5 (`figure5_lambda_vs_n`) | λ_min vs `n`, with the exact `−1/(n−1)` overlay for `K_n`. |
| Table 1 (`table1_comparison.csv`) | Per-family summary (Section 7). |

---

## 10. Key Takeaways for the Report

1. **Random cut ≈ 0.5 always** — confirmed empirically (0.496–0.501), matching
   the linearity-of-expectation proof.
2. **Spectral wins decisively on clean bipartite (1.0)** and beats random across
   all noisy levels, with a margin set by `|λ_min|`.
3. **λ_min is the single predictor.** Every cut-fraction trend (vs eta, vs p, vs
   n) is mirrored by the corresponding λ_min trend.
4. **Spectral fails where there is no usable structure** — dense ER and complete
   graphs, with the failure worsening as `n` grows.
5. **λ_min = −1 is necessary but not sufficient.** The disjoint trap has λ_min =
   −1 yet no advantage, because the bipartite theorem requires connectivity.
6. **Threshold rounding is a safety net**, never worse than sign rounding (by
   construction), and it cushions the complete-graph and disjoint-trap failures
   back to ≈ 0.5.

---

## 11. Reproducibility Notes

- Every trial is seeded; the same seed drives graph generation and algorithm
  randomness, so all CSV rows are reproducible.
- The eigensolver uses shift-invert (`sigma=-2.0`), not `which='SM'`. On
  degenerate eigenspaces (complete graph, disjoint trap) the returned eigenvector
  within the smallest eigenspace is not uniquely determined; this is the source of
  the spectral-sign variance reported for those two families and is expected, not
  a bug.
- All numbers in this document were read directly from `results/*.csv` produced
  by the full run (`python3 maxcut/experiments.py`).
