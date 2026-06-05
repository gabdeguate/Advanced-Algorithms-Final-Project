# Report Notes: Spectral vs Random Cuts for Max-Cut

These notes explain the current experiment outputs and connect them to the main
theory questions. Most runs use graphs with `n = 300` and `20` random seeds. The
bipartite, noisy bipartite, and sparse Erdos-Renyi runs use edge probability
`p = 0.05`; the dense Erdos-Renyi sweep uses `p = [0.05, 0.1, 0.2, 0.5, 0.9]`.
Two additions probe the failure regime further: an n-sweep over
`n = [100, 200, 300, 600]` (fewer seeds at `n = 600`, since the threshold sweep
is expensive on dense graphs) for dense ER (`p = 0.5`) and complete graphs, and
a disjoint-union "trap" at `n = 300` -- a tiny complete-bipartite `K_{5,5}` piece
glued to a huge dense ER component (`p = 0.5`).

Relevant output files:

- `figures/figure1_cut_vs_noise.png`: cut fraction as noise increases.
- `figures/figure2_lambda_vs_noise.png`: smallest eigenvalue as noise increases.
- `figures/figure3_cut_vs_er_density.png`: cut fraction as ER density increases.
- `figures/figure4_cut_vs_n.png`: spectral cut vs n (dense ER, complete).
- `figures/figure5_lambda_vs_n.png`: smallest eigenvalue vs n (dense ER, complete).
- `figures/table1_comparison.csv`: summary table across graph families.
- `results/*.csv`: raw trial-level data.

## Main Experimental Result

The experiments compare three methods:

- Random cut: assigns every vertex to one of two sides uniformly at random.
- Spectral sign cut: computes the smallest eigenvector of the normalized
  adjacency matrix and cuts by the sign of each coordinate.
- Threshold spectral cut: uses the same eigenvector, but leaves near-zero
  coordinates unassigned while sweeping thresholds; in this implementation,
  unassigned vertices are completed with seeded random choices.

The main pattern is clear: spectral methods strongly outperform random cuts
when the graph has bipartite or near-bipartite structure. As more intra-side
noise is added, the graph becomes less bipartite, the smallest eigenvalue moves
away from `-1`, and the spectral advantage decreases.

The new complete-graph and dense Erdos-Renyi outputs show the complementary
failure regime. When there is no bipartite-like structure and `lambda_min` is
close to zero, spectral rounding no longer gives a meaningful improvement over
the random baseline.

## Table 1 Interpretation

The comparison table shows:

| Graph family | Random cut | Spectral sign | Threshold spectral | lambda_min |
|---|---:|---:|---:|---:|
| Bipartite | 0.497 +/- 0.014 | 1.000 +/- 0.000 | 1.000 +/- 0.000 | -1.000 +/- 0.000 |
| Noisy bipartite eta=0.2 | 0.496 +/- 0.010 | 0.835 +/- 0.002 | 0.836 +/- 0.002 | -0.759 +/- 0.008 |
| Erdos-Renyi p=0.05 | 0.496 +/- 0.010 | 0.660 +/- 0.005 | 0.663 +/- 0.005 | -0.484 +/- 0.007 |
| Complete graph | 0.500 +/- 0.003 | 0.463 +/- 0.051 | 0.501 +/- 0.002 | -0.003 +/- 0.000 |
| Disjoint trap | 0.499 +/- 0.004 | 0.452 +/- 0.074 | 0.507 +/- 0.003 | -1.000 +/- 0.000 |

The random cut stays close to `0.5` in every graph family, matching the theory
that a random assignment cuts each edge with probability `1/2`.

On bipartite graphs, both spectral methods cut essentially all edges. This is
because bipartite graphs have `lambda_min = -1`, and the smallest eigenvector
separates the two sides of the bipartition.

On noisy bipartite graphs at `eta = 0.2`, spectral methods still do much better
than random: about `0.835` instead of `0.496`. The graph is no longer perfectly
bipartite, but `lambda_min = -0.759` is still far below zero, showing that a lot
of bipartite structure remains.

On Erdos-Renyi graphs, spectral methods also outperform random in this run.
This should not be interpreted as recovering a planted bipartition. These graphs
have no planted bipartite structure. The smallest eigenvalue here is
`lambda_min = -0.484`, not near zero, because the graph is sparse: with mean
degree `d ~ 15`, random-matrix theory places the bulk spectral edge of the
normalized adjacency near `-2*sqrt(d-1)/d ~ -0.499`, which matches the observed
value. So the negative eigenvalue and the cut above `0.5` come from the bulk
spectrum of a sparse random graph -- random fluctuations -- not from a hidden
bipartition. For dense ER, where the mean degree grows with `n`, this bulk edge
tends to zero and the spectral advantage would vanish.

On the complete graph, `lambda_min = -1/(n-1) = -0.003` for `n = 300`, which is
essentially zero at this scale. The sign cut is not useful in this degenerate
smallest-eigenspace setting: it averages `0.463`, below the random baseline.
The threshold method recovers only a near-balanced complete-graph cut, about
`0.501`, which is not a substantive improvement over random.

The disjoint trap is the most instructive row. Its `lambda_min = -1.000`, the
"perfect" bipartite value, yet the spectral sign cut is only `0.452` -- no better
than random, and in fact slightly below it. This breaks the naive reading of the
diagnostic: `lambda_min = -1` does not by itself guarantee a good cut. The
bipartite theorem requires the graph to be **connected**; this graph is not. The
`-1` comes entirely from the tiny `K_{5,5}` piece, the smallest eigenvector
localizes there, and it says nothing about the huge dense component that holds
> 99% of the edges. Section "Disjoint-union trap" below works through the
mechanism.

## Figure 1: Cut Fraction vs Noise

Figure 1 plots mean cut fraction against the noise level `eta` for noisy
bipartite graphs.

The random cut curve stays flat around `0.5` for all noise levels:

| eta | Random | Spectral sign | Threshold spectral |
|---:|---:|---:|---:|
| 0.00 | 0.497 | 1.000 | 1.000 |
| 0.05 | 0.498 | 0.953 | 0.953 |
| 0.10 | 0.497 | 0.910 | 0.910 |
| 0.20 | 0.496 | 0.835 | 0.836 |
| 0.40 | 0.495 | 0.724 | 0.727 |
| 0.80 | 0.498 | 0.668 | 0.671 |
| 1.00 | 0.497 | 0.659 | 0.662 |

The spectral curves start at `1.0` when `eta = 0`, because the graph is exactly
bipartite and all edges can be cut. As `eta` increases, intra-side noise edges
are added. These edges conflict with the bipartition, so the best sign-based cut
cannot cut every edge anymore.

The important conclusion from Figure 1 is that spectral performance decreases
smoothly as the graph becomes less bipartite. Even at `eta = 1.0`, the spectral
methods still cut about `0.66` of the edges, which is above the random baseline,
but the advantage is much smaller than at low noise.

Threshold rounding is only slightly better than sign rounding in these outputs.
By construction it can never be worse: the plain sign cut (`t = 0`, every vertex
assigned) is included as a candidate in the threshold sweep, so threshold
rounding is guaranteed to be at least as good as sign rounding and wins only when
some nonzero threshold strictly beats it. The small gains here suggest that most
eigenvector coordinates already have useful signs, and there are not many
ambiguous near-zero vertices where thresholding can make a large difference.

## Figure 2: lambda_min vs Noise

Figure 2 plots the smallest eigenvalue `lambda_min` of the normalized adjacency
matrix as noise increases.

| eta | lambda_min |
|---:|---:|
| 0.00 | -1.000 |
| 0.05 | -0.931 |
| 0.10 | -0.866 |
| 0.20 | -0.759 |
| 0.40 | -0.603 |
| 0.80 | -0.510 |
| 1.00 | -0.484 |

For an exact bipartite graph, `lambda_min = -1`. The figure starts exactly
there at `eta = 0`.

As noise increases, `lambda_min` rises toward zero. This means the graph is
moving away from perfect bipartiteness. The same trend appears in Figure 1:
as `lambda_min` becomes less negative, spectral cut quality falls.

Together, Figures 1 and 2 support the main claim: the smallest eigenvalue is a
useful diagnostic for whether spectral Max-Cut rounding will beat a random cut.

## Figure 3: Cut Fraction vs ER Density

Figure 3 plots mean cut fraction against the Erdos-Renyi edge probability `p`.
This is the non-planted failure-case sweep.

| p | Random | Spectral sign | Threshold spectral | lambda_min |
|---:|---:|---:|---:|---:|
| 0.05 | 0.496 | 0.660 | 0.663 | -0.484 |
| 0.10 | 0.500 | 0.611 | 0.613 | -0.340 |
| 0.20 | 0.501 | 0.575 | 0.576 | -0.230 |
| 0.50 | 0.501 | 0.538 | 0.539 | -0.117 |
| 0.90 | 0.500 | 0.512 | 0.513 | -0.042 |

As density increases, `lambda_min` moves toward zero and the spectral advantage
shrinks. The sparse `p = 0.05` graph still gives a spectral cut around `0.66`,
but by `p = 0.9` the threshold spectral cut is only about `0.513`, close to the
random baseline.

## Figures 4 and 5: n-sweep (is the failure asymptotic?)

Figure 3 varies density at fixed `n = 300`. A natural worry is that the failure
is an artifact of that one size. Figures 4 and 5 vary `n` instead, at fixed
structure, for two families: dense ER (`p = 0.5`) and the complete graph.

Spectral sign cut vs `n`:

| n | Dense ER (p=0.5) | Complete K_n |
|---:|---:|---:|
| 100 | 0.564 | 0.459 |
| 200 | 0.547 | 0.468 |
| 300 | 0.538 | 0.474 |
| 600 | 0.526 | 0.414 |

Smallest eigenvalue vs `n`:

| n | Dense ER (p=0.5) | Complete K_n | -1/(n-1) |
|---:|---:|---:|---:|
| 100 | -0.201 | -0.010 | -0.010 |
| 200 | -0.143 | -0.005 | -0.005 |
| 300 | -0.117 | -0.003 | -0.003 |
| 600 | -0.082 | -0.002 | -0.002 |

For dense ER at fixed `p`, the mean degree `d = p(n-1)` grows with `n`, so the
bulk spectral edge `-2*sqrt(d-1)/d` moves toward zero: `lambda_min` rises from
`-0.201` to `-0.082`, and the spectral sign cut decays from `0.564` toward `0.5`
(`0.526` at `n = 600`). The trend is monotone, confirming the failure is
**asymptotic**, not an `n = 300` artifact -- with more vertices the small sparse
advantage would keep shrinking.

For the complete graph, `lambda_min` matches the exact `-1/(n-1)` to three
decimals at every `n`, and the sign cut stays at or below `0.5` (the dip to
`0.414` at `n = 600` is the high-variance degenerate-eigenspace effect discussed
under question 9; threshold rounding stays near `0.501`). The complete graph is
the clean analytic endpoint of the dense-ER trend: `lambda_min -> 0`, no spectral
advantage.

## Disjoint-union trap (lambda_min = -1 is not sufficient)

This experiment is a deliberate counterexample to the headline diagnostic. The
graph is the disjoint union of a tiny complete-bipartite `K_{5,5}` (25 edges) and
a huge dense ER component on the other `290` vertices (`p = 0.5`, ~20,900 edges).
The two pieces share no edges.

The results: `lambda_min = -1.000`, `random = 0.499`, `spectral_sign = 0.452`,
`threshold = 0.507`.

Why `lambda_min = -1`? The `K_{5,5}` piece is exactly bipartite, so its
normalized adjacency has eigenvalue `-1`. The dense piece has `lambda_min`
near `-0.17`, so it does not compete. The global smallest eigenvalue is `-1`,
and the corresponding eigenvector is **localized**: it is nonzero only on the ten
`K_{5,5}` vertices and exactly zero on all 290 dense vertices.

Why does the spectral cut still fail? Sign rounding cuts the 25 `K_{5,5}` edges
correctly, but the eigenvector says nothing about the dense component. Its 290
coordinates are zero up to floating-point noise, so their signs are effectively
random, and the dense component -- which holds more than 99% of the edges -- gets
a random split. The overall cut is therefore about `0.5`, no better than random,
even though `lambda_min` is the "perfect" `-1`.

This is the connectivity caveat of the bipartite theorem made concrete: the
theorem `lambda_min = -1 <=> bipartite <=> sign rounding cuts every edge` holds
only for a **connected** graph. On a disconnected graph the smallest eigenvalue
can be set by a negligible component while the bulk of the edges are invisible to
the smallest eigenvector.

It is also a clean contrast between the two rounding rules. Threshold rounding
recovers the random baseline (`0.507`): for any threshold `t > 0` the dense
component's near-zero coordinates fall in the unassigned band and are
random-completed (~0.5), while the `K_{5,5}` edges are still cut. The sweep keeps
the best candidate, so threshold rounding is robust to the localization that
drags the plain sign cut below random.

## Answers to the Nine Questions

### 1. Why does a random cut achieve expected cut value 1/2?

For each edge `(i, j)`, the two endpoints are assigned independently to one of
two sides. There are four equally likely assignments:

```text
(+,+), (+,-), (-,+), (-,-)
```

The edge is cut in exactly two of these four cases: `(+,-)` and `(-,+)`.
Therefore,

```text
Pr[edge is cut] = 2/4 = 1/2.
```

By linearity of expectation:

```text
E[number of cut edges]
  = sum over edges Pr[edge is cut]
  = m * 1/2.
```

So the expected cut fraction is `1/2`. This is confirmed by the outputs: random
cut is about `0.497` on bipartite graphs, `0.496` on Erdos-Renyi graphs, and
about `0.495` to `0.498` across noisy bipartite graphs. It is also about
`0.500` on the complete graph and across dense Erdos-Renyi densities.

### 2. What does it mean for a graph to be close to bipartite?

A graph is bipartite if its vertices can be split into two groups so that every
edge goes between the groups and no edge lies inside a group.

A graph is close to bipartite if most edges can be explained by such a split,
with only a small fraction of edges violating it. In this project, the noisy
bipartite graphs are close to bipartite when `eta` is small: they start as
bipartite graphs and then receive intra-side noise edges.

The outputs show this clearly. At `eta = 0`, the spectral cut fraction is
`1.000`. At `eta = 0.2`, it is still about `0.835`, meaning the bipartite
structure is weakened but still strong.

### 3. Why is the smallest eigenvalue relevant to bipartiteness?

For the normalized adjacency matrix `M = D^{-1/2} A D^{-1/2}`, bipartite graphs
have smallest eigenvalue `lambda_min = -1`.

Intuitively, a very negative eigenvalue means there is a vector whose values
tend to have opposite signs across edges. That is exactly the structure needed
for a good cut: adjacent vertices should often be placed on opposite sides.

This is why `lambda_min` predicts spectral cut performance in the outputs.
When `lambda_min = -1`, spectral cuts all edges. When `lambda_min` rises toward
zero, the spectral cut fraction decreases.

One caveat: this clean correspondence assumes the graph is **connected**. The
bipartite theorem (`lambda_min = -1` iff bipartite iff sign rounding cuts every
edge) is stated for a connected graph with at least one edge. The disjoint-trap
experiment shows what goes wrong otherwise: a disconnected graph can have
`lambda_min = -1` set by a tiny bipartite component, with the smallest
eigenvector localized there, while the rest of the edges are left uncut.

### 4. For a d-regular graph, how is the smallest eigenvalue of A/d related to sum (x_i + x_j)^2?

For a `d`-regular graph, the normalized adjacency matrix is:

```text
M = A/d.
```

If `x` is an eigenvector of `M` with eigenvalue `lambda`, then:

```text
M x = lambda x.
```

The key identity is:

```text
sum_{(i,j) in E} (x_i + x_j)^2
  = d(1 + lambda) ||x||^2.
```

So if `lambda` is close to `-1`, then `1 + lambda` is close to zero, and the
sum is small. A small value of this sum means that for many edges:

```text
x_i + x_j approx 0,
```

or equivalently:

```text
x_i approx -x_j.
```

This is the algebraic reason the smallest eigenvector is useful for Max-Cut on
nearly bipartite graphs.

### 5. Why does x_i approx -x_j on many edges suggest a good cut?

If `x_i` and `x_j` have opposite signs, then sign rounding puts vertices `i`
and `j` on opposite sides of the cut. That means edge `(i, j)` is cut.

Therefore, if many edges satisfy:

```text
x_i approx -x_j,
```

then many edges will have endpoints with opposite signs after rounding. This
produces a large cut fraction.

This is exactly what happens in the bipartite experiment: `lambda_min = -1`,
the eigenvector has opposite signs across edges, and the spectral cut fraction
is `1.000`.

### 6. What is the difference between sign rounding and threshold rounding?

Sign rounding assigns every vertex immediately:

```text
x_i = +1 if v_i >= 0
x_i = -1 if v_i < 0
```

Threshold rounding treats small eigenvector coordinates as uncertain. For a
threshold `t`:

```text
x_i = +1 if v_i > t
x_i = -1 if v_i < -t
x_i = 0  if |v_i| <= t
```

The zero entries are unassigned partial-cut vertices. In this code, those
unassigned vertices are later completed with seeded random choices, and the
threshold giving the best final cut fraction is selected.

Because the sign cut (`t = 0`) is one of the thresholds the sweep tries,
threshold rounding is always at least as good as sign rounding. In the outputs
the improvement is small: for example, at `eta = 0.4`, sign rounding gives
`0.724` and threshold rounding gives `0.727`.

### 7. How should one measure the quality of a partial cut?

A partial cut assigns only some vertices. In this code, assigned vertices have
values `+1` or `-1`, and unassigned vertices have value `0`.

The metric used is `bad_edge_fraction`. It looks at edges incident to the
assigned set. An edge is considered bad if:

- both endpoints are assigned to the same side, or
- exactly one endpoint is assigned and the other is unassigned.

Then:

```text
bad_edge_fraction = bad edges / max(1, edges incident to assigned vertices).
```

Lower is better. A low bad-edge fraction means the partial assignment is already
consistent with a good cut. After the partial cut is completed into a full cut,
the final quality is measured by ordinary cut fraction.

### 8. On which graph families should spectral methods outperform random cuts?

Spectral methods should outperform random cuts on graph families with strong
bipartite or near-bipartite structure.

The outputs support this:

- Bipartite graphs: random `0.497`, spectral `1.000`.
- Noisy bipartite at `eta = 0.2`: random `0.496`, spectral about `0.835`.
- Noisy bipartite at `eta = 1.0`: random `0.497`, spectral about `0.66`.

So the clearest answer is: spectral methods should outperform random cuts on
exact bipartite graphs and noisy bipartite graphs, especially when the noise
level is low or moderate.

### 9. On which graph families might spectral methods fail to improve over a random cut?

Spectral methods might fail to improve over random cuts on graphs with no
bipartite-like structure, especially when `lambda_min` is close to zero and the
smallest eigenvector does not encode a useful two-way split.

The complete graph is the cleanest failure case in these outputs. It has no
special bipartition, and `lambda_min = -0.003` is close to zero. Random cut is
`0.500`, spectral sign is `0.463`, and threshold spectral is `0.501`. Thus the
spectral methods do not produce a meaningful improvement over random; sign
rounding is worse, and threshold rounding only finds the essentially balanced
complete-graph cut.

The complete graph also explains *why* sign rounding can dip below random there.
Its normalized adjacency is `M = (J - I)/(n-1)`, with eigenvalue `+1` on the
all-ones vector and `-1/(n-1)` on the entire zero-sum subspace -- an
`(n-1)`-dimensional smallest eigenspace. Any zero-sum vector is a valid smallest
eigenvector, so `eigsh` returns an arbitrary one, and the sign split it induces
is essentially arbitrary. That is the source of the large `+/- 0.051` variance in
the complete-graph row. An adversarial choice makes it stark: `v = (n-1, -1, ...,
-1)` has zero sum, so it is a legitimate smallest eigenvector, but sign rounding
puts one vertex on one side and the other `n-1` on the other, cutting only `n-1`
of the `n(n-1)/2` edges -- a cut fraction of `2/n` (about `0.0067` at `n = 300`),
far below random. Threshold rounding's cut-fraction sweep avoids that worst case,
which is why its complete-graph result stays near `0.5`.

The disjoint trap is a second, qualitatively different failure: there
`lambda_min = -1.000`, the most negative value possible, yet spectral sign
(`0.452`) is still no better than random. The diagnostic looks ideal but the
smallest eigenvector is localized on a negligible component, so it carries no
information about the edges that matter. This shows the failure mode is not only
"`lambda_min` near zero" -- it is "the smallest eigenvector does not encode a
balanced split of the edges that dominate the graph," which can happen even at
`lambda_min = -1` when the graph is disconnected.

The dense Erdos-Renyi sweep shows the same trend without using a deterministic
complete graph. At `p = 0.05`, spectral methods still cut about `0.66` of edges
because sparse random graphs have negative spectral fluctuations. As `p`
increases, `lambda_min` moves toward zero and the spectral advantage shrinks:
at `p = 0.9`, random cut is `0.500`, spectral sign is `0.512`, and threshold
spectral is `0.513`.

So the final answer to question 9 is: spectral methods can fail to improve over
random on dense non-planted graphs, especially complete or near-complete graphs,
where `lambda_min` is close to zero and the smallest eigenvector does not reveal
a meaningful bipartition.

## Short Conclusion

The experiments support the main claim: spectral Max-Cut works well when the
graph is bipartite or close to bipartite. The smallest eigenvalue explains this
behavior. When `lambda_min` is near `-1`, the smallest eigenvector has opposite
signs across many edges, so sign rounding gives a strong cut. As noise increases,
`lambda_min` rises away from `-1`, and the spectral advantage shrinks.

The added experiments answer the failure-case question directly. When
`lambda_min` is close to zero and there is no bipartite-like structure --
complete graphs, dense Erdos-Renyi -- spectral rounding falls to the random
baseline or below it. The n-sweep shows this is asymptotic: at fixed density the
spectral cut keeps decaying toward `0.5` as `n` grows, not just at `n = 300`.

The disjoint trap sharpens the claim from the other direction. `lambda_min = -1`
is necessary but not sufficient: on a disconnected graph the smallest eigenvalue
can be `-1` while the smallest eigenvector localizes on a negligible component
and the spectral cut is no better than random. The right one-line summary is that
spectral Max-Cut wins exactly when the smallest eigenvector encodes a balanced
split of the edges that dominate the graph -- which `lambda_min` near `-1`
predicts well for connected, near-bipartite graphs, and fails to predict for
disconnected or structureless ones.
