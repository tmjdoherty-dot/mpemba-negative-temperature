# No-Mpemba theorems at negative temperature: what survives, what breaks, and why

Author: Thomas Doherty, with computational and Theory assistance from Claude (Anthropic)

Builds on [`../classical/`](../classical/README.md), which follows the Mpemba overlap a₂ along the whole
inverse-temperature line, through T = ±∞ into β < 0.

## The question

Some classes of models provably show no Markovian Mpemba effect at any positive initial temperature:
- symmetric single wells under overdamped Langevin dynamics (Liu, Vu, Chétrite, van Wijland & Hayakawa,
  [arXiv:2606.03445](https://arxiv.org/abs/2606.03445));
- monotone many-body systems, such as the ferromagnetic Ising model in a strong field (Ohga, Hayakawa & Ito,
  [arXiv:2410.06623](https://arxiv.org/abs/2410.06623)).

Both proofs rest on the FKG inequality plus order-preserving dynamics. When the energy is bounded, Gibbs starts also
exist at negative temperature (inverted populations, hotter than T = ∞). Can those starts lift the exclusion, and if
so, by what mechanism?

## Short answer

1. **Exclusions on a total order survive negative T.** On a totally ordered state space, FKG is Chebyshev's sum
   inequality, which holds for every probability measure, including e^{+|β|V}. So symmetric single wells, birth–death
   ladders and mean-field (permutation-symmetric) spins show no Mpemba effect at any real temperature.
2. **Exclusions on a partial order can break.** For interacting degrees of freedom, FKG needs the lattice condition
   for e^{−βE}, which depends on the sign of β. A ferromagnet's Gibbs state is associated at T > 0; at T < 0 it is an
   antiferromagnet's (field reversed) and association fails.
3. **In the Ohga–Hayakawa–Ito class and its continuous analogue, the weak effect appears at T < 0.** Nonmonotone a₂
   was found in 17% of random strong-field Ising instances and 10% of cooperatively coupled 2D Brownian wells. Both
   are 0% at every positive temperature, as the theorem requires.
4. **The strong effect (a zero of a₂) stays forbidden at every real temperature**, positive or negative (theorem).
5. **Mechanism: screening, and an edge where T = −0 looks like T = ∞.** At T < 0 the fast degrees of freedom polarise
   first, toward high energy, and through the ferromagnetic coupling cancel the slow one's field. At the edge of the
   class (field = sum of couplings), the slow degree of freedom is as free at T → −0 as at T = ∞. Its overlap must
   then leave and return, which forces a turning point.
6. **A hard constraint never unlocks it.** Hard-core particles in a monotone potential (Ohga et al.'s second example)
   stay forbidden at both signs: a constraint carries no energy, so reversing β leaves it unchanged.

## Setting and notation

- Detailed-balance dynamics at bath inverse temperature β_b > 0.
- Gibbs start at β (β < 0 allowed when the energy is bounded); a₂(β) = Σ_x ℓ₂(x) π_β(x), where ℓ₂ is the slowest
  left eigenvector.
- **Weak (Lu–Raz) effect:** |a₂| is nonmonotone on the hot side (β < β_b), i.e. some hotter start has a smaller slow
  amplitude. Hotter means smaller β, so every negative temperature is hotter than T = ∞.
- **Strong effect:** a₂(β) = 0 at some β ≠ β_b.
- **Monotone class:** a partial order on states with energy E decreasing along it (spins: h_i ≥ Σ_j J_ij; 2D well: V
  increasing in |x| and |y|), comparable-only transitions, and attractive (order-preserving) rates.

## Theorems

**Lemma 0 (the slow mode is monotone).** For reversible monotone dynamics with a simple slow eigenvalue, ℓ₂ is monotone
in the order. Iterates of an up-set indicator stay increasing and converge to ±ℓ₂. Checked in every instance of a
monotone class (12,934 runs).

**Theorem 1 (T > 0: no weak or strong effect).** da₂/dβ = −Cov_β(ℓ₂, E). If π_β satisfies the FKG lattice condition,
the covariance of increasing ℓ₂ and decreasing E has a fixed sign, so a₂ is monotone. For ferromagnetic Ising this
holds iff βJ ≥ 0; for a potential submodular in (|x|, |y|) iff β ≥ 0.

**Theorem 2 (all real β: no strong effect).** For β < β_b, π_β is π_b tilted by e^{(β_b − β)E}, a decreasing function.
π_b is a positive-temperature ferromagnet, hence associated, so a₂(β) < a₂(β_b) = 0 on the whole hot side, at either
sign of T. The same argument covers the cold side. Only the bath state's association is used, which is why this
survives at negative T while Theorem 1 does not.

**Theorem 3 (total order: no weak effect at any β).** Every measure on a totally ordered set is associated, so
Theorem 1 holds for all real β. This covers symmetric single wells (r = |x| on a walled half-line; the half-problem
slow mode is strictly monotone), birth–death ladders and mean-field spins.

**Proposition (edge-Rolle).** In the Ising class, put a slow spin s exactly at the edge (h_s = Σ_j J_sj) and every other
spin strictly inside. Then for Γ_s/Γ_fast small enough, a₂ has a turning point at some β < 0.
1. As Γ_s → 0, ℓ₂ → f(σ_s).
2. The top level is {all down, all down with s up}, so a₂(−0) − a₂(∞) = O(Γ_s).
3. At β = 0 the Gibbs state is a product measure, so |a₂| is still strictly increasing there.
4. With equal end values and no zero allowed, |a₂| must rise and fall.

## Discrete example: strong-field ferromagnetic Ising

Random graphs N = 2–8, J_ij ≥ 0, h_i = (1 + δ_i) Σ_j J_ij, single-flip rates Γ_i φ(β_b ΔE) with Glauber, Metropolis
or e^{−x/2}, β_b W ∈ {0.3, 1, 3, 10}. Exact diagonalisation; Lu–Raz threshold 0.1%.

| ensemble | n | a₂ monotone at β > 0 | strong zeros (any β) | **nonmonotone at β < 0** | Ohga energy crossing, β > 0 / T_h < 0 |
|---|---|---|---|---|---|
| random, rates spread 10⁻²–1 | 3000 | 100% | 0 | **17.0%** | 0% / 15.0% |
| random, equal rates | 2000 | 100% | 0 | 0.2% | 0% / 0.2% |
| δ scan (N = 4) | 2000 | 100% | 0 | 5.0% | 0% / 5.8% |
| uniform rings (± one slow or strong-field site) | 920 | 100% | 0 | 0% | 0% / 0% |
| control: J = 0 | 1000 | 100% | 0 | 0% | 0% / 0% |
| control: mean field (total order) | 600 | 100% | 0 | 0% | 0% / 0% |

- **The effect lives near the class edge.** By the smallest margin min δ_i:

  | min δ_i | < 0.01 | 0.01–0.03 | 0.03–0.1 | 0.1–0.3 | ≥ 0.3 |
  |---|---|---|---|---|---|
  | weak at β < 0 | 28% | 23% | 12% | 1.2% | 0% |

- **The slow spin must be the one at the edge:** all 20,548 weak cases of a dense two-spin scan.
- **Adiabatic two-spin threshold:** a turn exists iff (h_s − J)/J < max_y 2(1 − s)(ys − 1) = 0.19968, with s(y) the
  logistic function.
- **Exactly at the edge** (slow spin at h_s = ΣJ, others inside; 1,600 instances): every instance turns. a₂(−0)/a₂(∞)
  = 1.145, 1.013, 1.0012, 1.0001 at Γ_s/Γ_fast = 10⁻¹…10⁻⁴. |a₂| rises to about 2.8× its T = ∞ value and returns, a
  median dip of 63% (deepest 96%).

## Continuous example: cooperatively coupled Brownian particle

Overdamped Langevin in a square box [−1, 1]², with V symmetric under x → −x and y → −y separately and increasing in |x|
and |y| (a single well). The coupling is cooperative, i.e. V is submodular in (|x|, |y|). Gibbs starts are even–even,
so the quarter box with reflecting edges suffices. Finite-volume discretisation with nearest-neighbour detailed-balance
rates (a monotone chain).

**Generic coupling,** V = k₁x² + k₂y² + c₁x⁴ + c₂y⁴ − g x²y² (n = 30, checked at 45 and 60):

| ensemble | n | a₂ monotone at β > 0 | strong zeros | nonmonotone at β < 0 |
|---|---|---|---|---|
| g > 0, margin d₁ = k₁/g − 1 ≤ 0.16 | 1500 | 100% | 0 | **9.7%** |
| g > 0, d₁ up to 2 | 500 | 100% | 0 | 0.4% |
| g = 0 (separable) | 500 | 100% | 0 | 0% |
| 1D symmetric single well (total order) | 500 | 100% | 0 | 0% |
| g < 0 (no theorem either side) | 800 | 98% | in 7 / 9 / 17 instances (β > 0 / β < 0 / cold) | 4.9% (2.0% at β > 0) |

The slow coordinate must be the one near the edge (146/147). The dips are shallow here (median 3% at n = 60).

**Coupling that saturates at the wall** (the edge-Rolle design): V = g x² + k₂y² − g x²φ(y), φ = 1 − (1 − y²/y_top²)²,
k₂ ≥ 2g.
- The top line y = y_top is flat in x and uniformly weighted.
- 36/36 configurations turn, with median dip 54% (deepest 84%).
- Grid-converged at fixed β (n = 30 → 80): |a₂|/|a₂(∞)| rises to about 2.3 at |β|W ≈ 5 and falls back to 1.1–1.5 by
  |β|W = 10–20.

**Mobility, and why a stretched trap is enough.** The effect needs the slow mode to be a clean function of the slow
coordinate. With isotropic mobility in the unit box the dip is ≤ 1%. Deepest dip over three baths:

| D_x/D_y | at the edge | margin 0.01 | margin 0.03 |
|---|---|---|---|
| 0.5 | 69% | 42% | 23% |
| 0.1 | 80% | 51% | 29% |

A trap V(x/L, y) on [−L, L] × [−1, 1] with isotropic mobility is exactly the unit-box problem with D_x/D_y = 1/L². So a
round bead in a trap 1.4× longer along the slow direction behaves like D_x/D_y = 0.5.

## What does not unlock

- **Hard-core exclusion in a monotone potential:** 0/1500 turns at either sign (theorem: product weight on a
  sublattice, FKG at every β).
- **Soft nearest-neighbour coupling:** inside the monotone-energy line, 0/2300 turns. In the sorted-position order,
  attraction is the antiferromagnet-like coupling, so FKG fails at β > 0 for attraction and at β < 0 for repulsion.
- **Why no turn appears on the open side:** with repulsion the top state is always unique (detaching a particle from
  the packed block lowers V and removes an adjacency). A degenerate edge would need attraction, which is protected at
  β < 0. So failing FKG is necessary but not sufficient.
- **Not one universal mechanism:** outside the monotone class (the g < 0 well), positive-T weak effects need
  *comparable* mobilities, the opposite of the negative-T screening turn.

## For an experiment

- **Preparation.** A negative-temperature start is the bath-temperature equilibrium of the inverted, rescaled
  potential κV with κ < 0, so a feedback trap can prepare it.
- **The turn is static.** ℓ₂ is an exact eigenfunction of the backward generator, so E[ℓ₂(X_t)] = a₂ e^{−λ₂t} at all t.
  The turn is therefore a property of the prepared ensembles. Resolving it at 3σ needs about 7×10³–2×10⁴ samples per
  start at the edge, and 3×10⁴–10⁵ for milder comparisons.
- **Not estimated:** showing the dynamical crossing in a model-free distance (histogram L1 or KL).

## New vs known

- **Known and used:**
  - the no-Mpemba theorems at T > 0 (2410.06623, 2606.03445);
  - FKG and Harris inequalities for ferromagnets;
  - negative-temperature states as antiferromagnetic ones;
  - monotonicity of slow modes in monotone reversible chains (standard argument).
- **Not found in the literature** (searches plus full reads of 2410.06623, 2606.03445, 2611.09391):
  - the total-order versus partial-order dividing line at negative T;
  - Theorem 2;
  - the negative-T weak effect in both classes;
  - the screening and edge-Rolle mechanism and the 0.1997 threshold;
  - the hard-constraint result.

## Reproducibility and provenance

Python 3.11, NumPy 1.26, SciPy 1.13. Scripts are in `code/` and write to `code/results/`; the Modal runners are in
`code/modal_jobs/`.

Part of the computation ran on a local PC later found to have faulty RAM. Every result is listed here by where it ran.

| ran on | scripts and results |
|---|---|
| Modal (clean hardware) | n1 spin census (matched a local run bit for bit); n2 Langevin census; n2c grid convergence; n9, n9c, n9d, n9e (mobility and cold baths); n10–n13 |
| local PC, repeat-run hash-checked | n7 edge-Rolle (spins and Langevin, bit-identical repeats) |
| local PC, not rechecked | n1b two-spin scan, n3 examples, n4/n4b exclusion, n5 coupling shapes, n6 mechanism test, n7b convergence, n7c race, n8 |

Results from the last row will be rerun on clean hardware before any formal use.

**Numerical note.** At cold baths (β_b W ≥ 100), recovering ℓ₂ = v/√π from a symmetrised dense eigenproblem loses all
precision in the high-energy states that negative-T starts sample. `nc_core.slow_left_sparse` solves the backward
generator directly (residual ≤ 10⁻⁶ λ₂). Every result here with β_b W ≤ 30 agrees between the two solvers to 2×10⁻⁹.

`notes/working_notes.md` has the full chronological notes, including failed predictions and corrections.

## Open questions

- A general threshold for N spins with several fast neighbours.
- A rigorous continuum version of Lemma 0 and of the edge proposition for diffusions.
- Why the dip is so sensitive to the slow mode's purity near the mode crossing.
- Strongly attractive exclusion (energy not monotone, no theorem): turns at β < 0 in 21% of instances but never at
  β > 0. Why?
