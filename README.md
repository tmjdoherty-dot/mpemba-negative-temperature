# Mpemba zeros on the whole β line: two papers, one zero pair (draft)

Author: Thomas Doherty, with computational and Theory assistance from Claude (Anthropic)

## questions

**Isn't negative temperature unphysical in Langevin dynamics? It would mean negative diffusion.**
Only if the *bath* were at negative temperature, and here it never is. The bath always stays at its usual positive temperature. Only the initial state is at negative temperature, and in a bounded box that's an ordinary, normalizable distribution weighted toward high energy (∝ e^{|β|V}). The dynamics after the quench are the standard ones.

**How would you prepare a negative-temperature start?**
Hold the particle at the bath temperature in the inverted, rescaled potential κV with κ < 0, then switch to V. For the wall geometry, the hidden zero needs an inverted potential only about 6.4 k_BT_b deep (see "How to see it in a lab").

**Is that still a *thermal* Mpemba effect?**
That's an open question. The start has the exact Gibbs form at β < 0, but it's prepared by changing the potential, not by heating. (The same rescaling gives any positive-temperature start too.) How the field should classify it? I wouldn't know!
In quantum spin systems the question is easier. For spins whose Hamiltonian is a Zeeman term, a global π pulse maps the Gibbs state at β exactly onto the Gibbs state at −β, the standard negative spin temperature of Purcell and Pound (1951). The bath stays positive there too. See "The quantum version" below and [`quantum/`](quantum/README.md).

**How do you order "hot" and "cold" when T can be negative?**
By β = 1/T, not T. Smaller β is hotter, so every negative temperature is hotter than T = ∞, and the β line runs continuously from the ground state (β = +∞) through T = ∞ (β = 0) to the top state (β = −∞).

**Real systems don't have infinite walls. Is there a physical system where a negative-temperature start is natural?**
Yes: spins in a magnetic field. Their energy is bounded with no walls, and a global π pulse turns the equilibrium state into an exact negative-temperature Gibbs state (as in Purcell and Pound's experiment). Relaxing under a positive-temperature bath with correlated noise, the overlap has a zero at T* = −T_b(1 − λ/μ). For long-lived singlet order T* ≈ −T_b, so ordinary inversion recovery is almost the Mpemba start. See the quantum folder for details and limits: the effect needs β_b ħω ≈ 0.1–1.

## Summary

If the overlap a₂ is followed along the whole inverse-temperature line, through β = 0 (T = ±∞) into β < 0, the Mpemba temperatures become points that move continuously as the potential changes. The wall result ([arXiv:2604.01543](https://arxiv.org/html/2604.01543)) and the linear-tail result ([arXiv:2609.32871](https://arxiv.org/html/2609.32871)) then look like two stages of one zero pair.

- With walls, the energy is bounded, so Gibbs starts at negative temperature exist. In the wall geometry a strong zero of a₂ sits at negative T, and the weak positive-T extremum is forced by it through Rolle's theorem.
- With linear tails there is no negative temperature, and the same zero sits at positive T: it is the strong effect at T_h ≈ 12 T_b.
- Moving one wall out continuously carries the zero from one regime to the other, through T = ∞.
- In random Markov chains, with a warm bath, the strong zero behind a weak direct Mpemba effect lies only at negative temperature in 71–90% of cases. Counting dips as well as zeros, the point behind it lies at negative temperature in 77–91% of cases at every bath temperature tested, and at positive temperature in only 0.1–2%.
- In open quantum systems (Lindblad/Davies dynamics, 2–3 spins), the β-line picture carries over exactly. For Zeeman spins with dipolar-type relaxation the negative-T zero has a closed form: T\* = −T_b(1 − λ/μ), with μ = 1/T₁ and λ the slow-mode rate. With long-lived singlet order, T\* → −T_b, so a π pulse on the equilibrium state is almost the Mpemba start (details in [`quantum/`](quantum/README.md)).

### Definitions (fixed from this draft on)

| Term | Definition |
| --- | --- |
| Strong zero | A real β ≠ β_b with a₂(β) = 0, on either side of β = 0 |
| Weak direct effect | Let T_c be the positive-T start (0 < β < β_b) with the largest \|a₂\|. Some hotter positive-T start has \|a₂\| at least 0.1% smaller (the Lu–Raz form) |
| Behind the effect | The hot-side (β < β_c) minimum of \|a₂\|: a strong zero if it reaches zero, otherwise a dip |
| Dip | A hot-side minimum of \|a₂\| that is not a zero, including a fall toward the top-state end T = −0 |
| Warm / cold bath | Warm: β_b W ≤ 3; cold: β_b W ≥ 10, with W the spread of energies |

All counts below use these definitions; any later change will be marked as one.

## Setup: a₂ on the whole β line

For a Markov jump process or overdamped Langevin dynamics with detailed balance at bath inverse temperature β_b, the slow-mode overlap of a Gibbs start at β is a ratio of two exponential sums:

```latex
a_2(\beta) = \frac{N(\beta)}{Z(\beta)}, \qquad N(\beta) = \sum_k c_k\, e^{-\beta E_k}, \qquad c_k = \sum_{x:\,E_x = E_k} \ell_2(x)
```

Here ℓ₂ is the slowest left eigenvector and c_k sums it over each energy level (degeneracy included). Z > 0 for every real β when the energy is bounded, so a₂ is real-analytic through β = 0 and is defined for β < 0.

Bounded energy is the normal situation for spins, lattice bands and a colloid between hard walls. A start at β < 0 is the Gibbs state of −V at |β|, so in a feedback trap it is prepared by equilibrating in the inverted (rescaled) potential and then switching to V. N(β_b) = 0 by orthogonality to the stationary state; every other real zero is a strong Mpemba temperature. Positive and negative T are simply two sides of one line, which runs from the ground state (β = +∞) through the uniform state (β = 0) to the top state (β = −∞).

## Three exact facts

N(β) is an entire function of β, so the parity of its zeros on any real interval is fixed by the signs at the interval's ends. The three end values are N(−∞) ~ c_top, N(0) = Σℓ₂ and N(+∞) ~ c_ground.

1. **Sign rule at negative T.** The number of zeros in β < 0 (with multiplicity) is odd if and only if sign c_top ≠ sign Σℓ₂. Here c_top is the level sum over the highest energy level; with a degenerate top level a single state's ℓ₂ does not work (68–91% agreement against 100% for the level sum in our tests). The converse direction "a negative-T zero exists, so the signs differ" is false, because zeros can come in pairs.
2. **Sign-change bound.** By Laguerre's extension of Descartes' rule to real exponential sums, the number of real zeros of N is at most S, the number of sign changes of c_k in energy order, with S minus the count even. If ℓ₂ is monotone in energy (S = 1), there is no strong Mpemba effect at any real temperature, positive or negative. This matches the no-Mpemba theorem for monotone systems ([arXiv:2410.06623](https://arxiv.org/pdf/2410.06623)); Metropolis dynamics on a complete graph gave no zeros in 18,000 random chains.
3. **Rolle.** Any zero β* hotter than the bath (β* < β_b, on either side of β = 0) forces an extremum of a₂ between β* and β_b. If that extremum falls at β > 0, it is a weak direct Mpemba effect. Rolle gives existence and an interval, not the location.

This extends the parity argument of Klich, Raz, Hirschberg and Vucelja ([PRX 9, 021060](https://ar5iv.labs.arxiv.org/html/1711.05829)). Their parity changes when a₂(T = ∞) changes sign; on the full line that is a zero passing through β = 0, and the whole-line parity is set by the ground and top levels alone.

## The wall paper on the β line

In the geometry of [arXiv:2604.01543](https://arxiv.org/html/2604.01543) the weak effect at T_M ≈ 24 T_b sits between the bath and a strong zero hidden at T* ≈ −193 T_b. We used their quartic V = (x² − 1)² − 0.2x with hard walls, T_b = 0.1 and L₊ = 2L₋; the paper does not state L₋ for Fig. 3, and L₋ ≈ 2.97 reproduces their T_M = 24.

| L₋ | L₊ | Weak extremum T_M | Hidden zero T* |
| --- | --- | --- | --- |
| 1.5 | 3 | 2.84 | −9.85 |
| 2.0 | 4 | 6.13 | −35.2 |
| 3.0 | 6 | 24.86 | −193 |
| 3.6 | 7.2 | 48.3 | −407 |

(Temperatures in units of the potential, bath T_b = 0.1. Converged to 10⁻⁴ in T_M under a 5× grid refinement.)

- The far wall on the deep side is the global maximum in every case (L₋ = 3: V(L₊) = 1224 against V(−L₋) = 64.6), so the sign rule forces the negative-T zero.
- Over a 20 × 20 grid of (L₋, L₊), every weak positive-T extremum came with a negative-T zero (167 of 167). The 17 cases with a zero but no positive extremum (L₊ ≈ L₋) have the extremum at β < 0 instead.
- Our β_M L₋⁴ ≈ 2.24 ln L₋ + 0.85 fits the form of their Eq. 13 to 13% rms; T* also grows like L₋⁴ (T*/T_M ≈ −8 at L₋ = 3).
- Their condition that the shallow side needs a nearby wall is, on the β line, the condition that the deep side reaches the highest energy.

A start exactly at T* removes the slow mode. With L₋ = 1.5 it reaches L1 distance 10⁻³ about 7,000 to 21,000 times sooner than the best positive-T start, depending on how close to the bath that start is allowed to be. As the threshold goes to zero the ratio tends to λ₃/λ₂ = 13,600, the same in both geometries; at loose thresholds (10⁻² and above) a start just above T_b wins, because T* begins almost as far from equilibrium as possible.

## The linear-tail paper, and the morph between the two

In the model of [arXiv:2609.32871](https://arxiv.org/html/2609.32871) the weak effect at T_w ≈ 3 T_b is the Rolle shadow of the paper's own strong zero at T_h ≈ 12 T_b, so no negative temperature is involved. We used their Figs 3/7 parameters (E_b = 2, ΔE = 0.6, f = 0.3, in units of k_B T_b), with the steep tail on the shallow-well side.

**The tail force is our choice.** The paper does not state F_max for those figures. We picked F_max = 25 because that single value reproduces both reported numbers: we get T_h = 11.9 and T_w = 3.06. Other values move both together (F_max = 20 gives 8.7 and 2.7; F_max = 30 gives 15.4 and 3.4).

To connect the two papers, we kept their potential, put a hard wall 0.3 beyond the shallow-side join, and placed a second wall a distance D beyond the deep-side join. As D grows, the system goes from walled to linear-tailed:

1. D ≤ 1.1: no real zero and no extremum. A complex zero pair near β ≈ −0.07 + 0.27i moves toward the axis.
2. D = 1.2 to 1.5: a weak positive-T extremum appears (T ≈ 5.0 falling to 3.5) while the pair is still off the axis, nearest at −0.15 + 0.12i.
3. D = 1.6: the pair lands on the negative-T axis as two strong zeros, T = −3.3 and −9.5.
4. D ≈ 1.87: the deep-side wall becomes the global maximum. One zero leaves through T = −0, which the sign rule requires at that moment; the other passes through T = ∞ (T = +632 at D = 1.9).
5. D ≥ 2: that zero settles at positive T (T = 13.1 at D = 3, 9.85 at D = 10), the linear-tail strong effect. The weak extremum stays near T ≈ 3 throughout.

So the walled geometry and the linear-tail geometry show one zero pair at two stages: at negative temperature in the first, at positive temperature in the second.

## How general: random chains

With a warm bath (β_b W ≤ 3), the strong zero behind a weak direct effect lies only at negative temperature in 71–90% of cases. Counting dips as well, the point behind the effect lies at negative T in 77–91% of cases at every bath temperature, and at positive T in only 0.1–2%. The census covers 4 rate ensembles × 3 sizes (n = 6, 10, 20) × β_b ∈ {1, 3, 10}, about 3,000 chains each.

We define the weak effect the Lu–Raz way: take the positive-T start T_c with the largest |a₂|, and require some hotter positive-T start with |a₂| smaller by at least 0.1%. Then we ask what lies hotter than T_c.

| Bath | Hotter real zero exists (Rolle) | That zero only at negative T | Minimum of \|a₂\| at negative T (zero or dip) |
| --- | --- | --- | --- |
| β_b = 1 | 98–100% | 77–90% | 77–91% |
| β_b = 3 | 84–99% | 71–85% | 83–89% |
| β_b = 10 | 37–85% | 30–72% | 82–91% |

(Energies spread over about one unit, so β_b W ranges from 1 to 10.)

**Why the sign survives through T = ∞.** When one zero lies hotter than T_c, it sits at negative T exactly when a₂(T = ∞) has the same sign as a₂(T_c); that holds 78–93% of the time. A rough argument starts from

```latex
\frac{da_2}{d\beta} = -\operatorname{Cov}_\beta(\ell_2, E), \qquad |\operatorname{Cov}_\beta(\ell_2, E)| \le \sigma_E(\beta)\,\sigma_{\ell}(\beta)
```

Between T_c and T = ∞ the Gibbs weight is spread over many states, and ℓ₂ is nearly uncorrelated with energy (median Spearman −0.17 to +0.08 across ensembles), so a₂ changes little over that stretch (median β_c W ≈ 0.93). A crossing needs the weight to pile onto a few states; on the hot side that happens only at negative T, where the zero typically sits at |β*| W ≈ 1.45.

The rigorous pieces. The crude version (if the integral of σ_E σ_ℓ from β = 0 to β_c is smaller than |a₂(β_c)|, no zero lies between T_c and T = ∞) never fails but covers only 2–15% of warm-bath weak effects. It is loose because the actual covariance is much smaller than σ_E σ_ℓ. A sharper version uses that smallness directly. The covariance changes with β at the rate −κ_β(ℓ₂, E, E), a third joint cumulant bounded by Δℓ W²/4, so

```latex
|a_2(0) - a_2(\beta_c)| \;\le\; \beta_c\, |\operatorname{Cov}_0(\ell_2, E)| \;+\; \frac{\beta_c^2}{2}\,\frac{\Delta\ell\, W^2}{4}
```

where Cov₀ is the slow mode's covariance with energy at infinite temperature and Δℓ its range. When the right side is below |a₂(β_c)|, the sign survives. Splitting [0, β_c] into K pieces, each with the exact covariance at its left end, tightens it further.

| Certificate | Warm bath (β_b W ≤ 3) | Cold bath (β_b W = 10, 30) |
| --- | --- | --- |
| σ_E σ_ℓ integral | 1–15% | 23–49% |
| Cov at T = ∞ + curvature (K = 1) | 18–26% | 22–37% |
| K = 4 pieces | 30–51% | 38–57% |
| K = 8 pieces | 47–57% | 45–67% |
| K = 16 pieces | 53–69% | 53–78% |

(n = 10, four rate ensembles.) None of the certificates ever failed. The one-piece version is the explanatory one: the sign survives because the slow mode is nearly uncorrelated with energy at infinite temperature, and that alone certifies about a fifth of warm-bath cases. More pieces approach the exact path of a₂ and explain less.

## Cold baths: dips instead of zeros

With a cold bath the effect is still cast from negative temperature (82–91% of weak effects at β_b W = 10), but more often by a dip than by a zero. The share of weak effects with a hotter strong zero falls from 98–100% at β_b W = 1 to 35–61% at β_b W = 30.

The sign rule says why. If no positive-T zero lies hotter than T_c, a strong zero at negative T is forced exactly when the top level's slow-mode sign differs from the sign of a₂(T_c). Of the weak effects without a zero, 99.3–100% have the top state on the same side as T_c, the side that heating overpopulates, so nothing forces a crossing and |a₂| only dips.

| β_b W | Top state on the overpopulated side | Weak effects with no hotter zero |
| --- | --- | --- |
| 1 | 9–23% | 0–2% |
| 3 | 9–26% | 2–8% |
| 10 | 27–57% | 17–51% |
| 30 | 42–67% | 39–66% |

(n = 10, four rate ensembles; ranges are across ensembles.) Zeros hidden beyond |β| = 10⁴ account for almost none of it: 2 cases in the whole sweep. The dips are not near-zeros either (median depth 0.2–0.6 of the maximum).

**Why cooling puts the top state on that side: the slow mode becomes a committor.** With a cold bath, ℓ₂ is close to a two-value function of the committor q(x), the probability of reaching the metastable valley A before the ground valley B:

```latex
\ell_2(x) \approx \ell_2(B) + \big(\ell_2(A) - \ell_2(B)\big)\, q(x), \qquad \text{sign change at } q^* = \frac{\ell_2(B)}{\ell_2(B) - \ell_2(A)}
```

Orthogonality to the equilibrium state makes q* of the order of A's equilibrium share, which shrinks exponentially as the bath cools. So the top state takes the overpopulated sign whenever its chance of falling into A first beats A's small equilibrium share. That this eigenfunction approaches a committor at low temperature is standard metastability theory; we have not seen it applied to the top state's sign.

| β_b W | Fit of ℓ₂ by the committor (correlation) | Committor predicts sign ℓ₂(top) | P(q(top) > q*) | Top state on the overpopulated side |
| --- | --- | --- | --- | --- |
| 1 | 0.88–0.98 | 38–77% | 30–70% | 8–20% |
| 3 | 0.97–0.99 | 66–80% | 32–51% | 10–31% |
| 10 | 0.997–1.000 | 80–91% | 40–62% | 26–62% |
| 30 | 1.000 (three ensembles; undefined in the fourth) | 92–98% | 40–69% | 41–71% |

(n = 10, four rate ensembles; correlation is the median per ensemble.) At β_b W = 30, P(q(top) > q*) matches the observed share to within 0.07 in every ensemble. The median q* sits within a factor of 2 of A's equilibrium share in three ensembles (for example 7.5 × 10⁻³ against 3.8 × 10⁻³) and a factor of 5.7 in the fourth. With a warm bath the two-value picture is too rough to predict the sign, which fits the much smaller share of zero-less weak effects there.

We first tried a cruder version, assigning each state the sign of the energy minimum it reaches by steepest descent. It failed (39–96% agreement with sign ℓ₂, no trend with cooling), as did predicting the share from valley sizes; the barriers matter, and the committor carries them.

## How to see it in a lab

A colloid in a feedback trap that imposes the walled double well can show the hidden zero with a modest inverted potential and no extra noise. The Gibbs state at temperature T in V is exactly the equilibrium state at the bath temperature in the rescaled potential κV, with κ = T_b/T. So a feedback trap can prepare any start, hot or at negative temperature, by holding the bead in κV; a negative-temperature start just has κ < 0.

1. **Prepare.** For the wall geometry with L₋ = 3, L₊ = 6 and T_b = 0.1, the hidden zero needs κ* = −5.2 × 10⁻⁴. That is an inverted potential only about 6.4 k_BT_b deep across the box; the L₋ = 1.5 geometry needs the same depth (6.5 k_BT_b). The bead then sits mostly near the far wall on the deep side.
2. **Quench.** Switch to V at t = 0 and record many trajectories.
3. **Compare.** Track the distance to equilibrium from the position histogram, against a T = ∞ start (κ = 0, a flat box) and against the paper's T_M start (κ = T_b/T_M).

In the L₋ = 1.5 simulation, at t = 1 (1/λ₃ ≈ 0.03, 1/λ₂ ≈ 384 in those units) the κ* start is within 10⁻¹⁰ of equilibrium in L1 distance while the T = ∞ start is still at 0.60. The two geometries share λ₂ and λ₃, so the L₋ = 3 case should look similar, though we simulated the time course only for L₋ = 1.5.

A rule of thumb for the depth. The inverted potential needed for T* has depth |β*|ΔV ≈ ln(π_deep/π_shallow) + ln β_b, where π_deep/π_shallow is the equilibrium population ratio of the two wells: the hidden zero is where the inverted start leaves the shallow well its equilibrium share, up to a slowly varying prefactor.

| Geometry | β_b | Depth \|β*\|ΔV (k_BT_b) | ln(π_deep/π_shallow) | Difference | ln β_b |
| --- | --- | --- | --- | --- | --- |
| L₋ = 1.5 | 5 | 3.49 | 1.90 | 1.59 | 1.61 |
| L₋ = 1.5 | 10 | 6.46 | 3.91 | 2.54 | 2.30 |
| L₋ = 1.5 | 20 | 11.18 | 7.92 | 3.26 | 3.00 |
| L₋ = 3 | 5 | 3.39 | 1.90 | 1.49 | 1.61 |
| L₋ = 3 | 10 | 6.35 | 3.91 | 2.44 | 2.30 |

(Colder baths fall below the eigensolver's precision for λ₂ at these grid sizes, so they are not listed.)

The protocol tolerates calibration error. With κ off by 10%, the slow-mode amplitude is 4% of a T = ∞ start's; off by 30%, it is 18%. A 50-bin histogram from 10⁴ trajectories has L1 noise of roughly 0.05, so the difference should be visible with ensembles of the size used in the linear-tail paper's simulations (5,000–10,000 particles). That paper lists large, accurate effective temperatures as an open experimental issue; this start needs none.

## The quantum version

Negative temperature is awkward in a Langevin setting but standard in spin systems, where a π pulse makes it. The folder [`quantum/`](quantum/README.md) repeats the question for Lindblad dynamics (Davies, Bloch–Redfield, local baths) on 2–3 spins-½ by exact diagonalisation. The short version:

- **Same theorems.** For a thermal start the overlap is Σ_k Tr(Π_k L₂) e^{−βE_k}/Z under any linear generator, so the three exact facts above hold unchanged. That held in 100% of about 6,900 random instances.
- **Quantum effects only restrict.** Davies coherence modes are invisible to every thermal start. Under Bloch–Redfield (non-secular) or local-bath dynamics, the slowest visible mode is often oscillatory (0.2–28% and 49–93% of instances). Then no strong zero occurs, only near misses.
- **A closed form at hot baths.** For Zeeman spins (the π pulse gives the exact negative-T Gibbs state) with dipolar-type relaxation, the zero sits at T\* = −T_b(1 − λ/μ), with μ = 1/T₁, whenever the slowest visible mode is flip-even. There is no positive-T zero at leading order. The formula was derived before the test and checked to four digits in a physical dipolar pair.
- **Long-lived singlet order.** T\* → −T_b, so the π-pulsed equilibrium state (inversion recovery) is nearly the Mpemba start. The start at T\* reaches 10⁻⁴ of equilibrium 16–20× sooner than any hot positive-T start, from farther away.
- **Interacting Hamiltonians.** Once H contains interactions, the π-pulsed state is no longer a Gibbs state of H, and its zero moves by 0.9–2.9× in β.
- **Platforms.** Transmon T₁ cascades and other one-quantum ladders cannot show the effect at any T. Room-temperature NMR is about 10⁻¹⁰ too weak. Electron-spin pairs at 1–4 K, or qubits with engineered baths, sit in the right range (β_b ħω ≈ 0.1–1).

No quantum paper found so far starts relaxation from a negative-temperature Gibbs state. One NMR experiment ([arXiv:2509.13451](https://arxiv.org/pdf/2509.13451)) has relaxed what is, in this language, a negative-spin-temperature start, without framing it that way.

## Caveats and questions for you

What has not been checked:

- Everything here is exact numerics on lattice discretisations and small Markov chains; no experiment and no proof beyond the three facts above.
- The two parameters the papers leave open were chosen by us: L₋ ≈ 3 for the wall paper's Fig. 3, and F_max = 25 for the linear-tail Figs 3/7. Each was picked because it reproduces the reported temperatures.
- The linear-tail orientation (steep tail on the shallow side) is our reading; the other orientation gave no positive-T zero.
- All percentages depend on the definitions in the box. A looser weak-effect definition (the hottest turning point of a₂) gave about 50%, partly because it picks up numerical noise on cold plateaus.
- The speedup numbers are for L₋ = 1.5; the eigenvalue ratio that sets the asymptote is the same at L₋ = 3.
- The quantum results are weak-coupling and Markovian, the hot-bath formula is leading order in β_b W (13% off at β_b ħω = 1), and the random ensembles are small and hand-built.

Open Questions:

1. Is a negative-temperature start realistic in your setups, for example a feedback trap that imposes the inverted, rescaled potential before the quench?
2. In the linear-tail model, does the strong zero at T_h ≈ 12 T_b come from the same mechanism you describe for the wall, now seen on the positive side of the β line?
3. Is there a counting argument for why a₂ usually keeps its sign through T = ∞?
4. Quantum version: is there a spin system (an ESR biradical, a qubit pair with a shared bath) with measured T₁ and singlet or two-spin-order lifetimes, where T\* = −T_b(1 − λ/μ) could be tested?

What has been tried on question 3, so far:

- Zeros spread uniformly in mean energy (infinite temperature then sits mid-range): predicted 72–96% of zeros at negative T against the observed fraction; wrong, no correlation across ensembles.
- A fair coin for the sign of a₂(T = ∞): wrong, the sign agrees with a₂(T_c) 78–93% of the time.
- Speed limits: rigorous, never violated, but certify only 18–26% of warm-bath cases with the explanatory one-piece bound (up to 53–69% with 16 pieces).
- The remaining gap is the near-zero correlation between ℓ₂ and energy at infinite temperature; a reason for it (beyond "the slow mode is set by barriers, not by energies") would close the argument.

## Files in this repository

| Path | What it is |
| --- | --- |
| `code/mpemba_core.py` | Shared tools: detailed-balance chains, slow mode, a₂(β) on the whole line, zero counting |
| `code/m1_*`, `code/m5*` | Random-chain census: sign rule, Laguerre bound, ensemble robustness, failure diagnosis |
| `code/m2*` | Wall model (arXiv:2604.01543): zero map, relaxation curves, speedup, check against the paper |
| `code/m3_*`, `code/m4*` | Antiferromagnetic Ising model on the complete bipartite graph; complex-β zeros and interlacing with Fisher zeros |
| `code/m6*` | Linear-tail model (arXiv:2609.32871) and the walls-to-tails morph |
| `code/m7*`, `code/m8*` | Weak effects as shadows; why the zero usually sits at negative temperature |
| `code/m9_*`, `code/m10*` | Cold baths, speed limits, committor picture, inverted-depth rule |
| `code/results/` | Text output of every run (plus small `.npy`/`.npz` data) |
| `notes/working_notes.md` | Running notes with every round of checks and corrections |
| `quantum/README.md` | The quantum version: Lindblad/Davies dynamics, the hot-bath formula, singlet order, platforms |
| `quantum/code/` | `qcore.py` (generators, left eigen-operators, a(β)) and `q1`–`q6`, with outputs in `quantum/code/results/` |

## Running

Python 3.11 with NumPy and SciPy. Run each script from inside `code/`, since the scripts import each other and write to `results/` by relative path:

```
cd code
python m2_wall_negT.py
```

`code/results/m5b_rows.npy` (71 MB) is not included; `m5b_ensembles.py` regenerates it. Run times on 12 cores range from seconds to about 10 minutes per script.

The quantum scripts run from inside `quantum/code/` (`q1_solomon.py` also imports `code/mpemba_core.py`):

```
cd quantum/code
python q6_singlet_pair.py
```

Each takes under about 3.5 minutes on 12 cores.

