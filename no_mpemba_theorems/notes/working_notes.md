# A class where the Mpemba effect is forbidden at T > 0 and allowed at T < 0

**Question.** Is there a class of models in which the Mpemba effect is rigorously forbidden for positive initial
temperatures but becomes possible once negative initial temperatures are allowed? A standard forbidden class is
symmetric single-well potentials under overdamped Langevin dynamics (Liu, Vu, Chétrite, van Wijland & Hayakawa,
arXiv:2606.03445, Sec. III.4). The interest is in a nonmonotonic a₂ and its mechanism.

These are chronological working notes (rounds 1–4); later rounds correct earlier ones where marked. The clean summary
is the README one level up.

Scripts `n1`–`n3`, outputs in `results/`. Large runs on Modal (clean hardware). The Modal spin census reproduced
the local run bit for bit on every headline flag (9,520/9,520).

## Answer in five lines
1. **The symmetric single well stays forbidden at negative T.** Its exclusion is FKG on a line, which is Chebyshev's
   inequality. That holds for every probability measure, including e^{+|β|V}. The same goes for every exclusion that
   rests on a total order: birth–death ladders, mean-field magnetisation, 1D monotone potentials.
2. **Negative T can only matter where the exclusion uses FKG on a partial order.** There, positive association of
   e^{−βE} needs βJ ≥ 0, i.e. ferromagnetic effective couplings. At β < 0 a ferromagnet's Gibbs state is an
   antiferromagnet's, and association fails.
3. **Such a class exists.** It is the Ohga–Hayakawa–Ito monotone class (arXiv:2410.06623): ferromagnetic Ising, field
   h_i ≥ Σ_j J_ij, attractive single-flip rates. Its continuum analogue is a 2D symmetric single well with cooperative
   coupling, V = U₁(|x|) + U₂(|y|) − g x²y² with g ≥ 0 and V increasing in |x| and |y|. In both:
   - **at T > 0:** a₂ is monotone, by theorem (100% of 12,000+ instances);
   - **at T < 0:** a₂ is **nonmonotone** in 17% of random spin instances and 10% of Langevin ones (grid-converged).
4. **The strong effect stays forbidden at every real temperature (theorem).** The class separates the two kinds of
   Mpemba effect: the strong one is excluded at both signs of T, the weak one only at T > 0.
5. **Mechanism: field screening that changes sign at negative T.** The fast degrees of freedom polarise first. At T > 0
   they align with their fields, and the coupling adds to the slow spin's field (h_s + J). At T < 0 they polarise
   toward high energy, and the coupling opposes the slow spin's field, leaving h_s − ΣJ. So the slow spin's population,
   which is what a₂ measures, first moves and then partly returns.
   - It needs the **slow** degree of freedom near the class edge h_s ≈ ΣJ: 20,548/20,548 two-spin weak cases and
     146/147 Langevin ones.
   - In the adiabatic two-spin limit there is a sharp threshold, δ* = (h_s − J)/J < 0.19968.

## 1. Theorems

Setting: a finite partially ordered state space (spin configurations in the componentwise order, or a grid in the
quarter box). Dynamics are detailed balance at β_b, and **monotone** (attractive: an increasing function stays
increasing under the semigroup). The slow mode λ₂ is non-degenerate (true in every instance here). Energy E is
**decreasing** in the order (spins: h_i ≥ Σ_j J_ij; Langevin: ∂V/∂|x_i| ≥ 0, written with the order reversed).

**Lemma 0 (slow mode is monotone).** For P = 1 + εR with small ε, P^t maps increasing functions to increasing
functions. Indicators of up-sets span all functions, so one of them overlaps ℓ₂. Its normalised iterates converge to
±ℓ₂, so ℓ₂ is monotone. Checked: monotone in every instance of a monotone class (12,520 at n = 30 and in 1D, plus 414 at n = 45 and 60).

**Theorem 1 (T > 0: no weak or strong effect).** da₂/dβ = −Cov_β(ℓ₂, E). If π_β satisfies the FKG lattice condition,
the covariance of the increasing ℓ₂ and the decreasing E is ≤ 0, so a₂ is monotone in β.
- For ferromagnetic Ising this holds iff βJ ≥ 0.
- For V submodular in (|x|, |y|) (g ≥ 0) it holds iff β ≥ 0.

So a₂ is monotone on 0 < β < ∞: no Lu–Raz weak effect and no strong zero among positive-temperature starts.
This is the a₂ version of Ohga–Hayakawa–Ito; their finite-time mean-energy version was also checked (below).

**Theorem 2 (all real β: no strong effect).** For any β < β_b, π_β = π_b · g / E_b[g] with g = e^{(β_b − β)E}, which
is decreasing in the order. π_b is a positive-temperature ferromagnet, so it is FKG, and
E_β[ℓ₂] ≤ E_b[ℓ₂] = 0. So a₂ < 0 on the entire hot side, of either sign of T. The same argument gives a₂ > 0 on the
cold side, so there is no strong direct or inverse effect at any real temperature. The proof uses association of
only the bath state, which is why it survives at negative T while Theorem 1 does not.

**Theorem 3 (total order: no weak effect at any β).** On a totally ordered set, every probability measure is associated
(Chebyshev's sum inequality), so Theorem 1 holds for all real β.
- It covers Liu et al.'s symmetric single well. With r = |x| on [0, L] and reflecting walls, ℓ₂ of the half problem
  is strictly monotone (Sturm–Liouville with Neumann ends) and V(r) is increasing. Then Cov_β(ℓ₂, V) has a fixed
  strict sign for every real β, and a₃ (= a₂ of the half problem) is strictly monotone on the whole β line.
- Walls are needed for β < 0 to exist; the conclusion does not depend on where they are.
- It also covers birth–death ladders in energy order and permutation-symmetric (mean-field) spins.

**So the rule is:** an FKG-based exclusion survives negative temperatures on a total order, and can fail on a partial
order, where association of e^{−βE} depends on the sign of β.

## 2. Spins: the Ohga–Hayakawa–Ito class (n1, Modal)

J_ij ≥ 0 on random graphs (N = 2–8), h_i = (1 + δ_i) Σ_j J_ij with δ_i ≥ 0. Rates are Γ_i φ(β_b ΔE) with
φ ∈ {Glauber, Metropolis, e^{−x/2}}, all attractive. β_b W ∈ {0.3, 1, 3, 10}, where W is the energy range. Grid down
to |β|W = 200. Weak effect means the Lu–Raz form: some hotter start has |a₂| smaller by ≥ 0.1% of the hot-side maximum.

| ensemble | n | ℓ₂ monotone | a₂ monotone on β > 0 | strong zeros (any β) | **a₂ nonmonotone at β < 0** | Ohga energy crossing, β > 0 pairs | crossing with T_h < 0 |
|---|---|---|---|---|---|---|---|
| random, rates spread 10⁻²–1 | 3000 | 100% | 100% | 0 | **17.0%** | 0% | 15.0% |
| random, equal rates | 2000 | 100% | 100% | 0 | 0.2% | 0% | 0.2% |
| δ scan (N = 4, rates spread) | 2000 | 100% | 100% | 0 | 5.0% | 0% | 5.8% |
| uniform ferro ring | 120 | 100% | 100% | 0 | 0% | 0% | 0% |
| ring + one slow site | 400 | 100% | 100% | 0 | 0% | 0% | 0% |
| ring + one strong-field site | 400 | 100% | 100% | 0 | 0% | 0% | 0% |
| control: J = 0 (product measure) | 1000 | 100% | 100% | 0 | 0% | 0% | 0% |
| control: mean field (total order) | 600 | 100% | 100% | 0 | 0% | 0% | 0% |

- **Theorems 1 and 2 were never violated.**
- Ohga's own finite-time statement (no crossing of mean energy at any t) also fails at negative T: 15% in the
  random ensemble.
- **The class edge.** The effect needs some δ_i small. By the smallest margin min δ_i:

  | min δ_i | weak at β < 0 |
  |---|---|
  | < 0.01 | 28% |
  | 0.01–0.03 | 23% |
  | 0.03–0.1 | 12% |
  | 0.1–0.3 | 1.2% |
  | ≥ 0.3 | 0% |

  The largest margin with a weak effect was 0.135. In the δ scan, the effect is 25% at δ = 0 and 0% for δ ≥ 0.1.
- **The turn** sits at β_c W between −2.2 and −142 (median −14). The dip in |a₂| below its value at β_c has median
  depth 8%, and is deepest at 83%.
- **The slow spin must be at the edge.** In a dense two-spin scan (n1b, 71,874 points), all 20,548 weak cases have the
  smaller margin on the slower spin. In the random ensembles, the weak rate is 12.7% when the slow spin (largest linear
  coefficient of ℓ₂) differs from the strongest-field spin, and 2.5% when it is the same spin.

## 3. Overdamped Langevin: a 2D symmetric single well (n2, Modal, n2c convergence)

The setup is a colloid in a square box [−1, 1]² with
V = k₁x² + k₂y² + c₁x⁴ + c₂y⁴ − g x²y².
- V is symmetric under x → −x and y → −y separately.
- With g ≥ 0, k_i ≥ g and c_i ≥ 0, V is increasing in |x| and in |y|: a single well with its minimum at the centre.
- g > 0 softens the x-stiffness as |y| grows (a saddle-type coupling).

Gibbs starts are even–even, so the relevant sector is the quarter box with reflecting edges, the 2D version of Liu
et al.'s half problem. The x and y mobilities differ (ratio 10⁻³–1). Discretisation: finite-volume grid,
nearest-neighbour rates D/h² · e^{−β_b ΔV/2}, a monotone chain when g ≥ 0. Margins are d_i = k_i/g − 1.

| ensemble | n | ℓ₂ monotone | a₂ monotone on β > 0 | strong zeros | **a₂ nonmonotone at β < 0** |
|---|---|---|---|---|---|
| C+: g > 0, d₁ ∈ [0, 0.16] | 1500 | 100% | 100% | 0 | **9.7%** |
| C+ wide: d₁ ∈ [0, 2] | 500 | 100% | 100% | 0 | 0.4% |
| separable (g = 0) | 500 | 100% | 100% | 0 | 0% |
| Liu class, 1D symmetric single well | 500 | 100% | 100% | 0 | 0% |
| g < 0 (no theorem on either side) | 800 | 0% | 98% | in 7 / 9 / 17 instances (β > 0 / β < 0 / cold) | 4.9% (2.0% at β > 0) |

- **The slow coordinate must be at the edge,** just as for spins: 146/147 weak cases. By the slow coordinate's margin:

  | slow margin | weak at β < 0 |
  |---|---|
  | < 0.01 | 48% |
  | 0.01–0.03 | 23% |
  | 0.03–0.06 | 5.9% |
  | ≥ 0.06 | 0% |

- **Grid convergence.** All 207 C+ cases rechecked kept their weak/non-weak label at n = 45 and n = 60 (from n = 30).
  The dip depth changed by a median of 0.011. At n = 60 the dip ranges from 0.4% to 23% (median 3%), shallower than
  for spins.
- **The g < 0 contrast** shows the theorem doing real work: without cooperative coupling there are weak effects and
  zeros at positive T as well.

## 4. Mechanism: the coupling screens the slow spin's field, with opposite sign at T < 0

Two spins: s (slow) and f (fast), with J = 1, h_s = 1 + δ and h_f large. With f fast, ℓ₂ ≈ σ_s, so
a₂(β) ≈ ⟨σ_s⟩_β − ⟨σ_s⟩_b.

The field felt by s depends on what f is doing:
- f up: h_s + J = 2 + δ.
- f random: h_s.
- f down: h_s − J = δ.

At β = −x < 0 the Gibbs weight favours high energy.
1. First f is pushed down, its high-energy state, at x ≈ 1/h_f.
2. That drops the field on s from about 1 + δ to δ. For small x, ⟨σ_s⟩ ≈ −x[(2 + δ) − 2q(x)], where
   q = 1/(1 + e^{−2xh_f}) is the weight of f down.
3. |⟨σ_s⟩| falls while q rises, and grows again only at x ≳ 1/δ.

The dip exists iff δ < max_y 2(1 − s(y))(y s(y) − 1) = **0.19968** (at y = 2.399, s the logistic function). Bisection on
the exact two-spin ⟨σ_s⟩ gives 0.0400 / 0.0891 / 0.1547 / 0.1886 / 0.1997 for fast-spin margins
δ_f = 0.1 / 0.3 / 1 / 3 / 100. The full dynamics agrees: the dense scan has weak cases up to δ = 0.15 at δ_f ≤ 1 and
none at 0.2.

At T > 0, f aligns up and the field on s grows from h_s to h_s + J. Coupling and field cooperate, which is FKG in
words, and the response is monotone. At the class edge h_s = ΣJ the screening at T < 0 is exact, and the slow spin is
left nearly free inside the high-energy band.

## 5. Worked examples (n3)

**Two spins:** J = 1, h_slow = 1 (edge), h_fast = 2, Γ_slow/Γ_fast = 0.01, Glauber, T_b = W.
- |a₂| as a fraction of its maximum: 0.60 at T = ∞, peak 1 at T_c = −0.479 W, back to 0.606 at T = −0.
- In L1 distance, the hotter start (T → −0) overtakes the T_c start at t·λ₂ = 0.012.
- The hotter start reaches 10⁻², 10⁻³ and 10⁻⁴ sooner by factors of 1.17, 1.07 and 1.07.

**Langevin**, the deepest C+ case: k₁ = 2.808, k₂ = 5.644, c₂ = 2.754, g = 2.806 (d₁ = 8×10⁻⁴), D_x/D_y = 0.037,
T_b = 3.33 W, n = 60.
- The turn is at T_c = −0.232 W and the dip at T_d = −0.053 W, where |a₂| is 0.77 of its value at T_c.
- In L1, the T_d start overtakes the T_c start at t·λ₂ = 0.087, from farther away (1.07 against 0.76).
- It reaches 10⁻², 10⁻³ and 10⁻⁴ sooner by factors of 1.14, 1.07 and 1.03.

The effect is modest in size. The point is qualitative: it is impossible at every positive temperature, and present at
negative ones.

## New vs known
- **Known:**
  - the no-Mpemba theorem for monotone systems at T > 0 (Ohga–Hayakawa–Ito 2410.06623);
  - the symmetric-single-well exclusion via FKG (2606.03445);
  - FKG/Harris for ferromagnets;
  - negative-temperature states as antiferromagnetic ones (standard);
  - slow-mode monotonicity for monotone reversible chains (folklore; the argument in Lemma 0 is standard).
- **Not found** (2410.06623, 2606.03445 and 2611.09391 read; searches on negative temperature + Mpemba, FKG + Mpemba):
  - that FKG-based exclusions survive negative T on total orders and can fail on partial orders;
  - Theorem 2 (no strong effect at any real β in the monotone class);
  - the negative-T weak effect in the Ohga class and in the 2D cooperative single well;
  - the screening mechanism and the δ* = 0.19968 threshold.
- None of the three papers mentions negative temperatures.

## Caveats
- Theorem 1 at T > 0 and Theorem 2 need Lemma 0, i.e. a non-degenerate slow mode (always the case here).
- The continuum statements are checked on grids up to 60 × 60, not proved for the PDE.
- The negative-T effect lives near the class edge, and its size is a few percent in Langevin and up to 83% in spins.
  Rates matter: equal rates give 0.2%, uniform rings 0%.
- Percentages depend on the hand-built ensembles.

## Open
- A general threshold for N spins (several fast neighbours; the slow spin's margin relative to ΣJ).
- A larger Langevin effect: other couplings (e.g. −g|x||y|) or a slow coordinate exactly at the edge with a
  very fast partner.
- At the edge h = ΣJ the top level is degenerate: all independent sets of the bond graph (a hard-core lattice gas).
  Is the T → −0 limit there related to blockade physics?

---

## Round 2 (same day): why the turn happens, a deep Langevin version, and what does not open

**⚠ Changes to the above.** Section 4's screening picture stays correct, but the cleaner reason for the turn is the
edge-Rolle argument (R2.1). The Langevin dips in Section 3 (median 3%) were small because of the coupling chosen. A
coupling designed from R2.1 gives a median dip of 54% (R2.2).

### R2.1 Edge-Rolle: at the class edge, T = −0 looks like T = ∞ to the slow degree of freedom
Put the slow spin s exactly at the edge (h_s = Σ_j J_sj), with every other spin strictly inside.
- The top energy level is then {all down, all down with s up}, so at T → −0 the slow spin is 50/50, exactly as at
  T = ∞.
- In the adiabatic limit ℓ₂ depends on σ_s alone, so **a₂(T = −0) = a₂(T = ∞)**.
- a₂ cannot vanish on the hot side (Theorem 2). So a₂ is either constant or leaves and returns: a turning point on the
  negative-temperature half-line is forced (Rolle). Away from the adiabatic limit, a₂(−0)/a₂(∞) = 1 + O(Γ_slow/Γ_fast).

n7 (random graphs N = 2–6, slow spin at the edge, the others' margins 0.05–1, 400 instances per rate ratio):

| Γ_slow/Γ_fast | weak at T < 0 | a₂(−0)/a₂(∞), median [range] | peak \|a₂\| / \|a₂(∞)\|, median | dip, median (deepest) |
|---|---|---|---|---|
| 10⁻¹ | 400/400 | 1.145 [1.058, 1.227] | 2.84 | 60% (96%) |
| 10⁻² | 400/400 | 1.013 [1.006, 1.019] | 2.66 | 62% (96%) |
| 10⁻³ | 400/400 | 1.0012 [1.001, 1.002] | 2.70 | 63% (95%) |
| 10⁻⁴ | 400/400 | 1.0001 [1.000, 1.000] | 2.88 | 65% (96%) |

T > 0 is monotone and there are no zeros, in every instance. This also explains the round-1 patterns:
- The slow spin must be near the edge: away from it, the T → −0 state is the single top state, a₂(−0) = ℓ₂(top) is an
  extreme value, and no return is forced.
- δ* ≈ 0.2 measures how far from the edge the forced turn survives.
- When all spins sit at the edge (δ scan, δ = 0), the top level is all independent sets of the graph. The slow spin is
  then not 50/50 at T → −0, which is why that ensemble gave 25% and not 100%.

### R2.2 A Langevin version with a deep, guaranteed dip
In the continuum the top line y = 1 is weighted by 1/∂_yV(x, 1). With −g x²y² that weight depends on x, so the T → −0
x-distribution differs from the uniform T = ∞ one and the return is not forced. The sharper switches −g x²y^{2m}
(m ≥ 2) make it worse (n5: 0/576 weak; already absent at the equilibrium level). The fix is a coupling whose softening
finishes flat at the wall:

V = g x² + k₂ y² − g x² φ(y),  φ = 1 − (1 − y²/y_top²)²,  k₂ = 2g(1 + d₂)

- φ(y_top) = 1 and φ′(y_top) = 0, so the top line is flat in x with an x-independent slope. It is exactly degenerate on
  the grid (y_top = last row) and uniformly weighted in the continuum.
- V is increasing in |x| and |y|, and submodular (FKG at T > 0 holds).
- Smooth and even in each coordinate.

n7 (n = 30; 36 cases: d₂ ∈ {0, 1, 3}, β_b W ∈ {0.3, 1, 3}, D_x/D_y = 10⁻¹…10⁻⁴):
- **36/36 weak at T < 0**, median dip 54% (deepest 84%), and a₂(−0)/a₂(∞) → 1 as D_x/D_y → 0
  (1.084 / 1.0078 / 1.0008 / 1.0001).
- T > 0 is monotone and there are no zeros.

**Grid convergence** (n7b, D_x/D_y = 10⁻³, β_b W = 1), |a₂|/|a₂(∞)| at fixed β:

| β W | −1 | −2 | −5 | −10 | −20 | −50 | −100 | −300 |
|---|---|---|---|---|---|---|---|---|
| n = 30, d₂ = 0 | 1.759 | 2.225 | 2.245 | 1.462 | 1.116 | 1.017 | 1.002 | 1.001 |
| n = 80, d₂ = 0 | 1.766 | 2.249 | 2.325 | 1.542 | 1.165 | 1.042 | 1.012 | 1.001 |
| n = 30, d₂ = 3 | 1.687 | 2.033 | 1.829 | 1.303 | 1.098 | 1.016 | 1.002 | 1.001 |
| n = 80, d₂ = 3 | 1.697 | 2.060 | 1.899 | 1.363 | 1.141 | 1.039 | 1.012 | 1.001 |

The rise to about 2.3× at |β|W ≈ 5 and the fall to 1.1–1.5 by |β|W = 10–20 are converged to a few percent. Only the
final approach (|β|W ≳ 50) moves with the grid, as expected from the top-row degeneracy.

**Race** (n = 60, d₂ = 0, D_x/D_y = 10⁻³, T_b = W): the turn is at T_c = −0.291 W, where |a₂| = 2.47 × |a₂(∞)|.

| hotter start | \|a₂\| / \|a₂(∞)\| | time saved to ε = 10⁻² | to 10⁻³ | to 10⁻⁴ |
|---|---|---|---|---|
| T = −0.1 W | 1.52 | 0.45/λ₂ | 0.42/λ₂ | 0.61/λ₂ |
| T = −0.05 W | 1.15 | 0.75/λ₂ | 0.72/λ₂ | 0.76/λ₂ |
| T = −0.02 W | 1.035 | 0.84/λ₂ | 0.90/λ₂ | 0.90/λ₂ |

Each hotter start begins farther away (L1 0.51–0.53 against 0.37) and overtakes almost at once (t·λ₂ = 0.002). The
saving tends to ln(|a₂(T_c)|/|a₂(T_h)|)/λ₂; for T = −0.02 W that is ln(2.47/1.035) = 0.87.

### R2.3 What does not open: hard constraints, and a puzzle (n4, n4b)
Ohga et al.'s second example: K hard-core particles in an increasing 1D potential (M = 6–12 sites).
- The Gibbs measure on sorted positions is a product weight on a sublattice, so it is FKG at every β, and the class
  is forbidden at both signs (theorem).
- **0 of 1,500 instances** show a turn at either sign. A hard constraint carries no energy, so reversing β leaves it
  unchanged.
- **Nearest-neighbour energy coupling ε.** In the sorted-position order, attraction plays the antiferromagnet. On
  x = (0,3), y = (1,2) the lattice condition needs βε ≤ 0. So FKG holds at β < 0 for attraction and at β > 0 for
  repulsion.
- Inside the monotone-energy line (|ε| ≤ smallest step) no turn appeared in 0/1,500 attraction and 0/800 repulsion
  instances. Repulsion designed at the edge (the smallest step at the packed block's boundary, with a slow bond)
  gave 0/3,000. So "FKG fails" alone does not produce a turn. ❓
- Attraction beyond the monotone-energy line (no theorem on either side): 21% weak at β < 0 and 0% at β > 0. ❓

### R2.4 How well the equilibrium picture predicts the dynamics (n6)
Test: does ⟨σ_slow⟩_β turn over at β < 0? This is an equilibrium-only check, with the slow spin taken as the largest
linear coefficient of ℓ₂.
- It holds in 97% of the dynamical turns (595/615).
- Only 54% of the equilibrium turns show up in a₂, because ℓ₂ mixes in other spins when the rates are not well
  separated.

---

## Round 3: what an experiment needs (all compute on Modal from here)

**R3.1 A round bead is not enough.** With isotropic mobility (D_x = D_y, one spherical colloid), the edge model of R2.2
turns only exactly at the edge, and the dip is ≤ 1% (n9, n9c):
- β_b W = 0.3–3: dip 0.7–1.1% at d₁ = 0, nothing at d₁ ≥ 0.01.
- Stiffer y (d₂ up to 100) does not help, and neither does a colder bath (β_b W up to 300).
- In every isotropic case the slow mode is still mostly a function of x (x-share 0.84–1.00).

**R3.2 A caught artifact (weird #42 again).** A first cold-bath scan (n9b) showed dips of 85–100%, grid-dependent and
with |a₂| ≈ 0, which Theorem 2 forbids. The cause was the dense solver's ℓ₂ = v/√π. At β_b W ≥ 100, π spans e^{−300},
and ℓ₂ loses all precision exactly in the high-energy states that negative-T starts sample.
- Fix: solve the backward generator directly with sparse shift-invert (`slow_left_sparse` in nc_core.py).
- Validation: the two solvers agree to ≤ 2×10⁻⁹ in ℓ₂ for β_b W ≤ 30, and differ by O(1) at 100 and 300.
- The sparse solver's residuals are ≤ 7×10⁻⁷ λ₂ everywhere, the constant mode is recovered to 10⁻¹³, and no
  theorem is violated.
- Every earlier run used β_b W ≤ 30, so earlier results are unaffected. The n9b numbers are discarded.

**R3.3 How much anisotropy is needed** (n9d, n9e; sparse solver; n = 60 and 90 agree to ≤ 0.6 points).

Deepest dip over β_b W ∈ {0.3, 1, 3}, with d₂ = 1:

| D_x/D_y | d₁ = 0 | d₁ = 0.01 | d₁ = 0.03 |
|---|---|---|---|
| 1 | 1.1% | – | – |
| 0.5 | 69% | 42% | 23% |
| 0.3 | 76% | 48% | 26% |
| 0.1 | 80% | 51% | 29% |
| 0.01 | 82% | 52% | 30% |

At one bath (β_b W = 1, d₁ = 0, d₂ = 1) the dip grows smoothly as the anisotropy increases:

| D_x/D_y | 1.2 | 1.1 | 1.05 | 1.0 | 0.9 | 0.8 | 0.7 | 0.6 | 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| dip % | 0 | 0 | 0.2 | 0.9 | 5.2 | 12.7 | 20.6 | 27.8 | 34.2 |
| y-content of slow mode (1 − x-share) | 0.94 | 0.46 | 0.14 | 0.048 | 0.012 | 0.004 | 0.002 | 0.001 | 0.000 |

- Above D_x/D_y ≈ 1.1 a y-mode becomes the slowest and the effect disappears.
- Below that, the dip tracks how pure an x-function the slow mode is: a few percent of y-content almost erases it.
  The negative-T start sits at y ≈ 1, where π_b has almost no weight, so any y-dependence of ℓ₂ there counts
  heavily.
- A cold bath separates the eigenvalues (λ₂/λ₃ down to 0.25) without purifying the mode, which is why it does not help.

**For a feedback-trap experiment:**
- A modest mobility anisotropy, 1.3–2×, turns a ~1% effect into 10–35% at a single bath.
- The class edge must be held to d₁ ≲ 0.03 (about 3% of the coupling) for dips of 20% or more.
- One route: a bead near a wall, using the wall-normal coordinate as the slow one (D_⊥/D_∥ ≈ 0.3–0.5 at a gap of
  about one radius). Not modelled: near a wall the mobility depends on position, so this needs a model with
  multiplicative noise. An ellipsoid (about 2–3×) is another option.

**R3.4 Two-bead version (no new compute).** Put the slow and fast coordinates on two beads of different sizes, coupled
by a feedback-imposed potential V(x₁, x₂). Mobility scales as 1/radius, so a radius ratio of 2 gives D ratio 0.5,
already in the 34–69% range of R3.3. This avoids the position-dependent mobility of the near-wall route.

**R3.5 Edge-Rolle as a proposition.**
*Setting:* the Ohga class, with spin s at the edge (h_s = Σ_j J_sj) and every other spin strictly inside
(h_j > Σ_k J_jk). All rates are fixed except Γ_s.

*Claim:* for Γ_s small enough, a₂(β) has a turning point at some β < 0, so a weak Mpemba effect between two
negative-temperature starts.

*Sketch:*
1. As Γ_s → 0, σ_s is conserved. The zero eigenvalue becomes doubly degenerate, and degenerate perturbation theory
   gives λ₂ = O(Γ_s) and ℓ₂ → f(σ_s), with f fixed by orthogonality to π_b. So
   a₂(β) → ⟨f(σ_s)⟩_β − ⟨f(σ_s)⟩_b uniformly in β.
2. The top level is {all down, all down with s up}, so ⟨σ_s⟩_{−∞} = 0 = ⟨σ_s⟩_0. Hence
   a₂(−∞) − a₂(0) = O(Γ_s).
3. At β = 0 the Gibbs state is a product measure (FKG), so d|a₂|/d(−β) at β = 0 is
   ≥ c = |f(+) − f(−)|·h_s·Var₀(σ_s)/2 > 0, uniformly in Γ_s. So |a₂(β₁)| ≥ |a₂(0)| + c|β₁|/2 at some fixed β₁ < 0.
4. For Γ_s small enough, |a₂(−∞)| < |a₂(β₁)|. With step 3, |a₂| rises and then falls on (−∞, 0): a turn.

It matches n7: a₂(−0)/a₂(∞) − 1 scales linearly with Γ_s/Γ_fast. The Langevin version needs, in addition, a top line
weighted uniformly (R2.2).

**R3.6 Not a universal mechanism (n10, the g < 0 trap, no theorem).**
- Its positive-T weak effects (16/800) occur only with comparable mobilities: ratio ≥ 0.1 gives 16/266, below 0.1
  gives 0/534.
- They are mostly at cold baths (β_b W = 30). Which coordinate is softer does not predict them (6/16, base rate 0.5).
- The negative-T screening turn needs the opposite: well separated mobilities. So outside the monotone class
  nonmonotone a₂ has at least one other origin, probably mode mixing. ❓

---

## Round 4: the dip law, a round bead in a stretched trap, and how many trajectories

**R4.1 Dip versus mobility ratio** (n11, sparse solver, n = 60; r = D_x/D_y from 0.001 to 1.05; 12 parameter sets).
- **Linear law at intermediate and cold baths.** At β_b W = 1 and 3, dip ≈ dip₀(1 − r/r*) for r in [0.1, 0.9],
  with rms 0.3–2 points.
  - At d₁ = 0: r* = 0.91–1.04.
  - At d₁ = 0.01: r* = 0.72–0.93.
- **Not linear at the warmest bath** (β_b W = 0.3). The dip stays nearly flat (82% → 68% by r = 0.5), then collapses
  between r = 0.8 and 1.
- **The cause is a mode crossing.** Above r ≈ 1.05 a y-mode is the slowest. The slow mode's bending at the top,
  B = max_x |ℓ₂(x, y_top) − ℓ₂(x, 0)| / range ℓ₂, grows linearly at small r (as the backward equation predicts near
  the wall: ∂_yℓ₂ ∝ (D_x/D_y)/(β_b ∂_yV)). It shoots up near the crossing (B = 0.77–0.84 at r = 1.05).
- So "the effect dies at isotropy" means only that, for this potential, the x/y mode crossing sits near r = 1.
- Theorems hold throughout: T > 0 monotone, no zeros.

**R4.2 A round bead in a stretched trap is enough (exact).** Take a trap V(x/L, y) on [−L, L] × [−1, 1] with isotropic
D. The change of variables x′ = x/L maps it exactly onto the unit-box model with D_x′/D_y = 1/L², on the grid as
well. So the anisotropy of R3.3 can be geometric: a trap about 1.4× longer in x than in y is r = 0.5 (34–68% dips),
and 3× longer is r ≈ 0.1 (51–80%). A feedback trap can impose that shape directly, with a round bead and no near-wall
mobility.

**R4.3 How many trajectories** (n12; d₂ = 1, n = 60, r ∈ {0.1, 0.5}, β_b W ∈ {0.3, 1, 3}).
- **The turn is static.** ℓ₂ is an exact eigenfunction of the backward generator, so E[ℓ₂(X_t)] = a₂ e^{−λ₂t} at
  all t, with no fast-mode contamination. The best time to compare two starts is therefore t → 0: the turn is a
  property of the prepared negative-T ensembles and can be checked by sampling them.
- **Samples per start for a 3σ difference** in ⟨ℓ₂⟩ (ℓ₂ normalised to unit variance at the bath):

  | setting | turn T_c vs hotter start | turn vs a half-dip start | turn vs T = ∞ (reference) |
  |---|---|---|---|
  | d₁ = 0 | 6.9×10³ – 2.2×10⁴ | 2.8×10⁴ – 8.6×10⁴ | 2×10³ – 6×10³ |
  | d₁ = 0.01 | 1.4×10⁴ – 3.0×10⁴ | 5.7×10⁴ – 1.2×10⁵ | – |
  | d₁ = 0.03 | 3.8×10⁴ – 5.3×10⁴ (only β_b W = 0.3 turns within \|β\| ≤ 50 β_b) | – | – |

- The hotter start was taken at the dip minimum within |β| ≤ 50 β_b. The turn sits at
  β_c/β_b ≈ −10 (β_b W = 0.3), −3 to −4 (1) and −1 to −1.5 (3).
- What these numbers need: ℓ₂ computed from the imposed potential and the measured diffusion coefficients. Model
  error enters as a systematic shift.
- Showing the dynamical crossing in a model-free distance (histogram L1 or KL) is a different and harder measurement,
  not estimated here.

**R4.4 Weird #54 explained (n13): in the exclusion process the edge exists only on the protected side.**
The edge-designed repulsive instances of R2.3 were never at an edge:
- **Repulsion.** E = ΣV + |ε|·(adjacent pairs). Moving the packed block's leftmost particle off the block lowers V
  *and* removes an adjacency, so the top state is always unique. Top-level size was 1 in all 1,500 instances.
- **Consequence.** |a₂(−0)|/|a₂(∞)| has median 6–12 and range 2–67: a₂(−0) sits at the extreme of ℓ₂, and no return
  is forced.
- **Attraction.** E = ΣV − ε·(adjacent pairs). Detaching costs −step + ε, which vanishes at ε = step, so the top can be
  degenerate. But attraction is the coupling that is FKG-protected at β < 0 (R2.3), so Theorem 1 forbids a turn there.

So the exclusion process has no edge on its open side: at the top, potential and repulsion pull the same way.
In spins they compete. At the top state (all down) the field term is at its maximum, but aligned ferromagnetic bonds
lower the energy, so the bonds pull away from the top. Flipping the slow spin therefore lowers E by only
2(h_s − ΣJ), which is zero at the edge. That competition is what allows a degenerate edge at all.

The general requirement for a negative-T turn in a monotone class, as far as tested, is therefore a degenerate (or
near-degenerate) top level on the open side, freeing the slow degree of freedom.
