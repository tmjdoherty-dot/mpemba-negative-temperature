# Mpemba effect past infinite temperature

**Question.** The Markovian Mpemba effect (Lu & Raz 2017; Klich, Raz, Hirschberg & Vucelja 2019)
lives in the overlap a₂(T) of a hot Gibbs start with the slowest relaxation mode. Everyone scans
T from T_b up to +∞ and stops. In inverse temperature β the Gibbs family continues smoothly through
β = 0 (T = ±∞) to β < 0 (negative temperature, inverted populations), which exists whenever the
energy is bounded (spins, lattice bands, a colloid between walls). What happens there, and in
complex β?

## Results (all exact numerics, scripts m1–m4b, outputs in results/)

1. **Sign rule.** a₂(β)·Z(β) = Σ ℓ₂(x)e^{−βE_x} is an exponential sum. Its real zeros on the whole
   line are bounded by the sign changes S of the energy-resolved slow mode (Laguerre/Descartes),
   with the same parity. An odd number of zeros lies at β < 0 iff sign ℓ₂(top state) ≠ sign Σℓ₂.
   Checked on 96k random chains (bound 100%, parity ≥ 99.4%, forced rule ≥ 99.7%).
2. **Hidden negative-T strong Mpemba is common.** Random detailed-balance chains: 11–39% have a
   strong zero at negative T, vs 2–8% at positive hot T; nearly all of them show no positive-T effect.
3. **The wall model (arXiv:2604.01543)** has a strong negative-T zero in 97% of geometries where
   the far wall on the deep-well side is the highest point (its own setup, L₊ = 2L₋: T* = −9.85),
   and none otherwise. Starting there relaxes ~10⁴× faster than any positive-T start, from almost the
   farthest possible distance. Protocol: equilibrate in −V (scaled), then switch to +V.
4. **The paper's weak effect is a shadow.** a₂ = 0 at β* < 0 and at β_b, so Rolle forces an extremum
   between them; every positive-T extremum in the grid (167/167) comes with a negative-T zero.
5. **Phase diagrams are slices of moving zeros.** In the Klich AFM Ising model one zero enters from
   T = −0, slides through T = ∞ (becomes 'direct'), through T_b (becomes 'inverse'). Klich's parity
   changes at T = ∞ are zeros crossing into negative T; the whole-line parity depends only on ℓ₂
   at the ground and top states.
6. **Complex β.** Mpemba zeros (zeros of a₂) interlace with Fisher zeros (poles of a₂) on the same
   curve, number ∝ N, offset ~1/N, and pinch the real axis together at the Néel transition.

## New vs known
- Known: Mpemba index and its parity (Klich et al. 2019); Lu–Raz mechanism; wall-induced weak effect
  (2604.01543); Fisher zeros; negative temperatures (Purcell–Pound, Ramsey, Braun 2013).
- Not found in the literature (searches + two full-text reads): negative-temperature Mpemba starts,
  the forced-zero sign rule, the Rolle-shadow reading of the wall effect, complex-β Mpemba zeros and
  their interlacing with Fisher zeros.

## Open
- ~~Linear tails: virtual zero?~~ Answered in A6: their own positive-T zero (T_h ≈ 12) casts it.
- Why are 48–54% of weak effects shadows of a zero that exists only at negative T? A counting argument?
- The 2–6% weak extrema with no real zero and no close complex zero: what makes them?
- Proof of the interlacing (two-saddle asymptotics), and the first-order case (mean-field Potts q = 3).
- An experiment: feedback-trap colloid (inverted potential) or a spin system with bounded energy.

---

## Addendum (review round 1): tightening

**⚠ Claims in the summary above that change** — see each item:
(2) "4–5× more common" is withdrawn; (3) "~10⁴× faster" needs the qualifiers in A4; (4) "shadow" is
now a theorem in one direction and ~95% empirical in the other, and the linear-tail (no-wall) case is
covered by a positive-T zero, not a virtual one.

**A1. What is a theorem (results 1, 5).** Let c_k = Σ_{x: E_x = E_k} ℓ₂(x) (level sums; entropy
included), N(β) = Σ_k c_k e^{−βE_k}. N is an entire function of β, so on any real interval the parity
of its zeros (with multiplicity) is set by the end signs (intermediate value theorem):
- sign N(−∞) = sign c_top (highest level with c ≠ 0), sign N(0) = Σ_x ℓ₂(x), sign N(+∞) = sign c_ground.
- Theorem: #zeros in (−∞, 0) is odd ⇔ sign c_top ≠ sign Σℓ₂ (both directions, with multiplicity).
- Theorem (Laguerre's rule of signs for real exponential sums): #real zeros ≤ S = sign changes of
  (c_k) in energy order, and S − #zeros is even. If ℓ₂ is monotone in energy (S = 1) there is no strong
  Mpemba at any real temperature, positive or negative (consistent with the no-Mpemba theorem for
  monotone systems, arXiv:2410.06623; Metropolis on a complete graph gave 0/18,000 here).
- Empirical, not a theorem: "a negative-T zero exists ⇒ the signs differ" is false (zeros can come in
  pairs; 2–6% of random chains).
- The M1 failures (129/36,000) were all numerical: 128 zeros beyond my |β| ≤ 2000 grid (nearly
  degenerate top or bottom levels, gaps 1e−5…1e−3, zeros at |β| ~ 1e3–1e4) and one zero at β = 3.01
  mistaken for the trivial zero at β_b = 3. With |β| ≤ 1e7: 129/129 fixed. Holds 100%.

**A2. Degenerate top level.** The rule is the level sum c_top, not a single state. Integer-energy
ensemble (81% degenerate tops): level-sum rule 99.97–100% (residue = same grid range issue), single-
state rule 68–91%.

**A3. Wall paper, quantitatively (2604.01543, T_b = 0.1, L₊ = 2L₋).**
- V(L₊) > V(−L₋) for every L₋ ≥ 1.2 checked (e.g. L₋ = 3: 1224 vs 64.6), and the right well is the
  deep one (V(±1) = ∓0.2), so the far deep-side wall is the global maximum.
- Their T_M = 24 (Fig. 3; lengths not stated in the paper) is reproduced at L₋ ≈ 2.97; at L₋ = 3 we get
  T_M = 24.86, converged to 1e−4 across a 5× grid refinement. There T* = −193. β_M L₋⁴ ≈ 2.24 ln L₋ + 0.85
  (13% rms), their Eq. 13 form. T* also scales ~L₋⁴ (T*/T_M ≈ −8).
- Rolle gives existence and an interval (the extremum lies in (β*, β_b)), not the location; the
  location match is just my solver reproducing their a₂.
- Smoothness: on a bounded box Z(β) and N(β) are entire and Z > 0 on the real line, so a₂ is real-analytic
  through β = 0. (Unbounded potentials: a₂ exists only for β > 0, or for β above a pole if ℓ₂ grows in
  linear tails.)

**A4. The speedup** (wall model, L₋ = 1.5, L₊ = 3, T* = −9.85), against the BEST hot positive start:

| ε | vs T ≥ 1.05 T_b | vs T ≥ 2 T_b | vs T ≥ 10 T_b |
|---|---|---|---|
| 0.3 | T* loses | ×0.3 | ×8,800 |
| 1e−2 | ×0.3 | ×16,000 | ×21,000 |
| 1e−3 | ×7,100 | ×18,000 | ×21,000 |
| 1e−4 | ×9,100 | ×16,000 | — (past window) |

As ε → 0 the ratio tends to λ₃/λ₂ = 13,602, a Kramers time-scale separation at T_b = 0.1. Any strong
zero would give this; it is not special to negative T. T* starts farther away than every positive start
(L1 1.96 vs ≤ 1.69).

**A5. Ensemble dependence** (5 ensembles × 4 graphs × β_b ∈ {1, 3, 10}, 6,000 chains each). In the
mirror window (negative zeros with |T*| ≥ T_b vs direct zeros with T > T_b) negative-T zeros are as
common as direct ones at β_b = 1 (0.03–0.05 each) and 1.0–2.9× more common at β_b = 10. The M1 "4–5×"
came mostly from zeros at |T*| < T_b (near T = −0). 70–90% of windowed negative zeros are hidden (no
positive-T zero). Ensemble-specific in size, robust in sign.

**A6. No-wall case (Sane & Bechhoefer, 2609.32871).** Their linear-tail model, with F_max ≈ 25 (not
stated for their Figs 3/7), reproduces both their numbers: strong zero T_h = 11.9 (paper ≈ 12), weak
extremum T_w = 3.06 (≈ 3). So their weak effect is the Rolle shadow of their own POSITIVE-T zero; no
virtual zero is needed. Morph (shallow wall fixed, deep-side wall moved out a distance D):
- D ≤ 1.1: no real zeros; a complex pair near β ≈ −0.07 + 0.27i moves toward the axis.
- D = 1.2–1.5: a weak extremum at T ≈ +3.5–5 with NO real zero anywhere (shadow of the approaching
  complex pair, nearest at −0.15 + 0.12i).
- D = 1.6: the pair lands on the negative-T axis (two strong zeros, T = −3.3 and −9.5).
- D ≈ 1.87: the deep wall becomes the global maximum; one zero leaves through T = −0, the other passes
  through T = ∞ (T = +632 at D = 1.9) and settles at T ≈ +9.85: the S–B zero.
The wall-paper and S–B effects are one zero pair at two stages.

**A7. How general is "shadow"?** Rolle: a zero hotter than β_b ⇒ an extremum (theorem). Converse, in
random chains (4 ensembles): 94–98% of weak direct extrema have a hotter real zero; for **48–54% that
zero exists only at negative T**. The 2–6% without one do NOT have unusually close complex zeros
(median distance 2.5–4 in β at β_b = 3), so the complex shadow seen in the morph is not general.

**A8. Literature re-check** (3 searches): still nothing on negative-temperature Mpemba starts,
complex-β Mpemba zeros, or a sign-rule/Laguerre bound. Nearest new items: reentrant-transition strong
Mpemba (2604.28117), no-Mpemba theorem for monotone systems (2410.06623), SEAQT with negative
nonequilibrium inverse temperature (2603.24522, a different notion).

## Addendum (review round 2)

**⚠ Claims that change:** A7's "48–54% only at negative T" is withdrawn as definition-dependent (it used
the hottest turning point of a₂ and picked up noise extrema on cold plateaus). With the Lu–Raz
definition (T_c = argmax |a₂| on the positive hot side; some hotter positive start with |a₂| smaller by
≥ 0.1%), the hotter zero is only at negative T in 71–90% (β_b ≤ 3), and A7's "94–98% Rolle" holds only
for warm baths: 98–100% (β_b = 1), 84–99% (β_b = 3), 37–85% (β_b = 10).

**B1. −9.85 vs −193.** Both have L₊ = 2L₋ (the paper's ratio; it gives no absolute lengths for Fig. 3).
L₋ = 1.5, L₊ = 3: T_M = 2.84, T* = −9.85 (my first pick; the speedup numbers in A4 are for this one).
L₋ = 3, L₊ = 6: T_M = 24.86, T* = −193 (matches their T_M = 24; use this as the main example).
λ₂ = 2.60e−3 and λ₃ = 35.40 in both, so the asymptotic speedup λ₃/λ₂ = 13,600 is the same.

**B2. Why mostly negative (m8, m8b; 36 configs = 4 ensembles × n ∈ {6, 10, 20} × β_b ∈ {1, 3, 10}).**
- Uniform-in-energy picture ❌: predicted (1 − u₀)/(1 − u_w) = 0.72–0.96, nowhere near the data.
- Not a coin: with one hotter zero, it is at negative T iff sign a₂(T = ∞) = sign a₂(T_c), and that holds
  78–93% of the time. Pooled (7,987 single-zero cases): the zero sits at |β*|W ≈ 1.45 (median) on the
  negative side, while β_c W ≈ 0.93: a₂ usually keeps its sign through T = ∞. A picture, not a proof.
- The robust number: the hot-side minimum of |a₂| (zero or dip) lies at negative T in 77–91% of weak
  effects (mean 85%; β_b = 1: 0.83, 3: 0.85, 10: 0.87).

**B3. The leftovers (no hotter real zero).** 0–16% at β_b ≤ 3, 15–63% at β_b = 10. ~90% are near-miss
dips of |a₂| at negative T (median depth 0.2–0.6 of the maximum) or a monotone fall to the T = −0 end;
positive-T dips are 0.1–2% of weak effects. So a weak effect can happen without a zero, but there is still
a minimum behind it, almost always at negative T.

**B4. F_max = 25 is our choice** (Sane–Bechhoefer don't state it for Figs 3/7); chosen because that one
value reproduces both T_h ≈ 12 and T_w ≈ 3. Also our choice: L₋ ≈ 3 (wall paper) and the linear-tail
orientation (steep tail on the shallow side; the other orientation gives no positive-T zero).

**B5. Draft for the authors**: physics_mpemba/draft_for_authors.md (local copy of the round-3 draft).

## Definitions (locked 2026-11-27; any later change will be marked as one)
- **Strong zero**: a real β ≠ β_b with a₂(β) = 0, either side of β = 0.
- **Weak direct effect**: T_c = the positive-T start (0 < β < β_b) with the largest |a₂|; some hotter
  positive-T start has |a₂| at least 0.1% smaller (Lu–Raz form).
- **Behind the effect**: the hot-side (β < β_c) minimum of |a₂|: a strong zero if it reaches zero, else a dip.
- **Dip**: a hot-side minimum of |a₂| that is not a zero (including a fall toward T = −0).
- **Warm / cold bath**: β_b W ≤ 3 / β_b W ≥ 10 (W = spread of energies).

## Addendum (review round 3)
- **Headline (strict)**: warm bath, the strong zero behind a weak direct effect is only at negative T in
  71–90% (m8b). **Broad**: zero or dip at negative T in 77–91% at every bath tested; at positive T 0.1–2%.
- **C1. Cold baths (m9, n = 10, β_b W ∈ {1, 2, 3, 5, 10, 20, 30})**: Rolle coverage 98–100% → 35–61%.
  Not zeros out of reach (2 beyond |β| = 1e4 in the whole sweep). It is the sign rule: 99.3–100% of
  zero-less weak effects have sign ℓ₂(top) = sign a₂(T_c), so no zero is forced; P(top on the
  overpopulated side) rises 9–23% → 42–67% and the leftover rate tracks it. Why it rises: open (guess:
  ℓ₂ becomes a basin label at cold baths). Dips are not near-zeros (depth 0.2–0.6).
- **C2. Speed limit**: da₂/dβ = −Cov_β(ℓ₂, E), |Cov| ≤ σ_E σ_ℓ ⇒ if ∫₀^{β_c} σ_E σ_ℓ dβ < |a₂(β_c)| there is
  no zero between T_c and T = ∞ (theorem; never failed). Covers 2–15% (warm) to 36–48% (β_b W = 30).
  Loose because ℓ₂ is nearly uncorrelated with E (Spearman median −0.17…+0.08): that near-zero
  correlation is the rough reason the sign survives.
- **C3. Experiment numbers**: κ* = β*/β_b; L₋ = 3: κ* = −5.2e−4, inverted depth 6.35 k_BT_b; L₋ = 1.5:
  κ* = −1.0e−2, 6.46 k_BT_b. κ off by 1/3/10/30% → |a₂|/|a₂(T = ∞)| = 0.003/0.010/0.04/0.18.
- Draft (draft_for_authors.md) updated: definitions box, strict + broad headline, cold-bath section, speed limit, lab section.

## Addendum (round 4; definitions unchanged)
- Cold-bath mechanism: ℓ₂ becomes a two-value committor; the top state takes the overpopulated sign iff q(top) > q*, q* ~ the metastable valley's equilibrium share. Predicts the 41–71% at β_b W = 30 to within 0.07. Energy-descent basins and valley sizes fail.
- Sharper speed limit: |a₂(0) − a₂(β_c)| ≤ β_c|Cov₀(ℓ₂,E)| + β_c² Δℓ W²/8; 18–26% of warm cases (K = 1), 53–69% with 16 pieces. Never violated.
- Depth rule: |β*|ΔV ≈ ln(π_deep/π_shallow) + ln β_b. Colder baths need a better λ₂ solver (weird #42).
- Metropolis on a complete graph: S = 1 in 4500/4500 chains (checked).
