# Negative-temperature Mpemba starts in open quantum systems

Author: Thomas Doherty, with computational and Theory assistance from Claude (Anthropic)

The classical write-up ([`../classical/`](../classical/README.md)) works with classical Markov chains and Langevin dynamics. There, a negative-temperature
start is the one awkward step, because it has to be built by inverting the potential. Quantum spin systems avoid
that step. Negative spin temperatures have been standard since Purcell and Pound (1951): a π pulse turns a positive-T spin state
into a negative-T one. Lindblad (Davies) master equations then describe relaxation to a positive-temperature bath with no
change of formalism. This folder asks what carries over, what is genuinely quantum, and which real platform could run the whole
protocol (positive-T bath, negative-T start). Everything is exact diagonalisation on 2–3 spins-½.

## Summary

1. **The β-line picture carries over exactly.** For a thermal start ρ_β = e^{−βH}/Z and *any* linear generator,
   a₂(β)·Z(β) = Σ_k d_k e^{−βE_k} with d_k = Tr(Π_k L₂): the level-traced energy-basis diagonal of the slow left
   eigen-operator. The sign rule, the sign-change bound and Rolle (the "three exact facts" of the classical write-up) hold
   unchanged. In about 6,900 random instances across three generators, the sign rule held 100%.
2. **What is quantum only restricts the effect.** Under Davies (secular) dynamics, oscillating coherence modes are invisible to every thermal start,
   at either sign of T. Under Bloch–Redfield (non-secular) or local-bath master equations, the slowest mode a thermal start can see is
   oscillatory in 0.2–28% and 49–93% of instances. A strong zero then needs Re a₂ = Im a₂ = 0 at once, which generically does not
   happen on the β line; only near misses remain (median min|a₂| = 0.1–0.4 of the maximum).
3. **New: a hot-bath formula for the negative-T zero.** Take spins with a Zeeman Hamiltonian, so a global π pulse gives the
   *exact* negative-temperature Gibbs state, and correlated (dipolar-type) relaxation. Suppose the slowest visible mode is even
   under a global spin flip, and the energy relaxes as a single mode at T = ∞. Then the strong zero sits at

   ```latex
   T^* = -T_b\,\bigl(1 - \lambda/\mu\bigr), \qquad \text{to leading order in } \beta_b W,
   ```

   with λ the rate of the slow mode and μ = 1/T₁ the energy relaxation rate. There is no positive-T zero at this order. The formula
   was derived before the test run. It matched 94% of random like-spin pairs with no false positives, and a physical
   dipolar pair to four digits.
4. **Long-lived singlet order turns inversion recovery into a Mpemba protocol.** When the singlet relaxes slowly (λ ≪ μ),
   T\* → −T_b: a π pulse applied to the equilibrium state is almost exactly the Mpemba start. The start at T\* is farther from
   equilibrium than every hot positive-T start, yet reaches 10⁻⁴ of equilibrium 16–20× sooner.
5. **The π pulse is exact only while H is Zeeman-dominated.** Once H itself contains interactions, a π-pulsed thermal
   state is no longer a Gibbs state of H. Its zero exists in only 42–64% of cases and sits 0.9–2.9× away in β. Perfect population
   reversal keeps the parity guarantee (100%).
6. **Platform.** Ladders that relax one quantum at a time (a transmon's T₁ cascade, a spin-S with Δm = ±1 only) cannot show a
   strong zero at any temperature. Room-temperature NMR has the right structure, but the effect is of order (polarisation)² ~ 10⁻¹⁰.
   The protocol needs β_b ħω ≈ 0.1–1, as in electron-spin pairs at 1–4 K in high field or qubits with an engineered bath.

## Questions

**Is the negative-temperature start thermal here?**
For spins whose Hamiltonian is a Zeeman term (H = −Σ h_i Z_i, the high-field limit), the global π pulse P = ΠX_i maps
e^{−βH} to e^{+βH} exactly, so Pρ_βP = ρ_{−β}. The start has the Gibbs form at β < 0 and is made the same way the
spin-temperature literature has made negative temperatures since 1951. The bath stays at its usual positive temperature.

**And when the spins interact through H?**
Then PHP ≠ −H, and the π-pulsed state is the Gibbs state of a different Hamiltonian, H_even − H_odd. Section 3 shows that
this matters. The way out (Section 4) is to put the interactions in the relaxation rather than in H, which is the normal NMR/ESR
situation: Zeeman ≫ secular couplings, relaxation by fluctuating dipolar couplings.

**Hasn't this been done?**
Not that the searches found. The closest papers are listed in Section 1. Two NMR experiments come near without framing it this way.

## 1. Literature

Read in full or nearly in full:

| Paper | What it does | Relation |
| --- | --- | --- |
| [arXiv:2603.24522](https://arxiv.org/html/2603.24522) (SEAQT qutrit) | Its "negative nonequilibrium inverse temperature" is β(t) = σ_HS/σ_HH of the *evolving* state | A different notion; no negative-T initial state, no β scan |
| [arXiv:2511.14552](https://arxiv.org/html/2511.14552) (NMR, ¹H–¹³C) | Population inversion of a qubit makes the genuine quantum Mpemba effect "maximally pronounced" | For one qubit an inverted state is a negative-T state, but it is not called one; the speedup comes from coherences, and one qubit has a single population mode |
| [arXiv:2509.13451](https://arxiv.org/pdf/2509.13451) (NMR, two ¹H, natural dipolar relaxation) | The "far" state ¼ − ε(I₁z+I₂z)/2 relaxes faster than a nearer state | That state is a (high-temperature) negative spin-temperature start; the speedup is exchange symmetry hiding the antisymmetric mode, not a β-line zero |
| [arXiv:2403.16959](https://arxiv.org/html/2403.16959v3) (Moroder et al.) | Davies maps; diagonal states skip complex gap modes; a complex gap needs two conditions | Used in Section 2 |
| [arXiv:2512.07561](https://arxiv.org/pdf/2512.07561v1) | Population-sorting unitaries on generic states | Descending sort only; never reversal, never Gibbs at β < 0 |
| [arXiv:2609.09988](https://arxiv.org/pdf/2609.09988), [arXiv:2603.04567](https://arxiv.org/pdf/2603.04567) | Conditions for the Markovian Mpemba effect from thermal starts | β_in > 0 only |
| [arXiv:2410.06623](https://arxiv.org/pdf/2410.06623) | No-Mpemba theorem for monotone systems | Covers the birth–death no-go in Section 5 |

Further searches combining "negative temperature", "population inversion", "spin temperature" or "inversion recovery" with Mpemba returned
nothing relevant. Known and used: Solomon's equations (1955), long-lived singlet order (Carravetta and Levitt, 2004), negative spin
temperature (Purcell and Pound, 1951).

## 2. The β line under quantum dynamics

If the slow eigenvalue is real and non-degenerate, L₂ can be chosen Hermitian. The overlap is then a real exponential sum in β
whose coefficients are d_k = Tr(Π_k L₂), so the classical theorems apply word for word. Only the level-traced diagonal of L₂ in
the energy basis enters; its off-diagonal part is invisible to every thermal start, positive or negative. The picture changes in three places:

- **Complex slow mode.** d_k is complex, so a strong zero is codimension 2. In Davies dynamics such modes are pure coherences
  (d_k = 0), so every thermal start skips them. In non-secular dynamics they carry population weight.
- **Degenerate levels.** Only the level sum counts. In a like-spin pair the antisymmetric mode has c_↑↓ = −c_↓↑. It looks visible in
  a fixed basis but is invisible after summing.
- **Non-unique steady state.** Pure intra-pair dipolar relaxation of two like spins conserves the singlet population (two zero
  modes). Any further one-body relaxation restores uniqueness.

`q2_generic.py`: random H = −Σh_iZ_i + Σg_iX_i + ΣJ_ijZ_iZ_j, with independent baths on each spin coupling through cos θ X_i + sin θ Z_i
(none commuting with H), coupling 10⁻³–10⁻¹, 1000 instances at N = 2 and 600 at N = 3, β_b ∈ {0.5, 2}.

| Generator | Slow mode invisible to thermal starts | Slowest visible mode complex | Strong zero at T < 0 | Strong zero at T > 0 | Sign rule |
| --- | --- | --- | --- | --- | --- |
| Davies | 0–29% | 0 | 0.4–1.2% | 0.9–2.2% | 100% |
| Bloch–Redfield | 0 | 0.2–28% | 0.3–1.7% | 0–2.2% | 100% |
| Local Lindblad | 0 | 49–93% | (fixed point not Gibbs) | – | 100% |

Where the visible mode is complex, the closest approach of |a₂| to zero on β < 0 is 0.11–0.30 of the maximum (Redfield, median) and
0.19–0.39 (local). Strong zeros are rare in these ensembles (ohmic spectra, local couplings), much rarer than the 11–39% of the
classical random-barrier chains. Zero frequencies are ensemble-dependent.

## 3. Ideal inversion versus a real π pulse

- Any continuous family of states running from the maximally mixed state to the top eigenstate crosses a₂ = 0 an odd number of times
  if and only if sign c_top ≠ sign Σc (intermediate value theorem in state space). So the parity guarantee does not depend on how the
  inversion is done, provided it ends at the top state. The anti-passive family (populations of ρ_{β₀} reversed in the energy basis)
  agreed in parity in 100% of instances.
- A global π pulse gives Pρ_βP = e^{−β(H_even − H_odd)}/Z, where H_odd and H_even are the parts of H that change sign or stay the same under a
  global flip. This equals ρ_{−β} only when H_even = 0. More generally, exact negative-T Gibbs states can be reached from positive-T ones
  by a unitary only when the spectrum is (affinely) reflection-symmetric.
- `q3_pipulse.py` (Davies, instances conditioned on a negative-T zero, interaction scale s multiplying g and J):

| s | Cases with a negative-T zero | π-pulse family has a zero | Its location / true \|β\*\| (median) | ⟨top\|P\|ground⟩² |
| --- | --- | --- | --- | --- |
| 0 (pure Zeeman) | 0 of 3000, in every cell | – | – | 1 |
| 0.1–0.3 | 0–9 of 3000 | 50–100% | 1.0–2.2 | 0.94–1.00 |
| 1 | 10–48 of 3000 | 42–64% | 0.9–2.9 | 0.41–0.80 |

Non-interacting spins with local baths have no zero at all: single-spin magnetisation is the slow mode, and it changes sign only once in
energy order. In these models the interactions that create the zero are the same ones that spoil the π pulse, so the error does not
shrink as s → 0. The samples are small (1–48 zero cases per cell).

## 4. Interactions in the bath, not in H

Take H = −Σh_iZ_i (so the π pulse is exact) and let relaxation run through two-body bath operators (random rank-2 tensors, dipolar-like).
`q4_zeeman_correlated.py`, Davies, 2000 instances per cell:

| N | Spins | Bath operators | β_b h = 0.5: zero at T < 0 / T > 0 | β_b h = 2 | β\*/β_b (median) |
| --- | --- | --- | --- | --- | --- |
| 2 | unlike | 2-body | 35% / 3.4% | 7.1% / 0 | −1.7 |
| 2 | like | 2-body | 79% / 0 | 14% / 0 | −1.2 |
| 2 | like | 2-body + 1-body | 12% / 0 | 0 / 0 | −2.3 |
| 3 | unlike | 2-body | 4.3% / 5.3% | 0.2% / 0.2% | −2.7 |
| 3 | like | 2-body | 0.9% / 0.1% | 0 / 0 | −1.1 |

For two spins the zero sits almost only at negative temperature and close to −T_b. A short calculation explains why.

**Derivation.** In the population sector, write the rates as k(x→y) = f_xy e^{−β_b(E_y−E_x)/2} with f symmetric and flip-invariant. Davies rates have this
form for any spectrum whose symmetric part is even in ω, up to O(β_b²). The symmetrised generator S(β_b) has off-diagonal
entries f_xy and diagonal −Σ_y f_xy e^{−β_bΔE/2}. If E(Px) = −E(x), then P S(β_b) P = S(−β_b). Expand the slow eigenvector,
v = v₀ + β_b v₁ + …, and take v₀ flip-even, so that v₁ is odd. Then

```latex
a_2 Z \propto \sum_x v(x)\, e^{-uE_x} \approx \tfrac{M}{2}u^2 - \beta_b m_1 u + \beta_b^2 s_2,
\qquad u = \beta - \beta_b/2,\quad M = \textstyle\sum v_0 E^2,\quad m_1 = \textstyle\sum v_1 E .
```

One root is the trivial β = β_b; the other is β\* = 2β_b m₁/M. First-order perturbation theory gives v₁ = −(S₀ + λ)⁻¹_⊥ (s₁ ⊙ v₀), with
s₁ = ½ S₀E. If the energy is itself a mode at T = ∞ (S₀E = −μE), this gives

```latex
\frac{\beta^*}{\beta_b} = -\frac{\mu}{\mu - \lambda}, \qquad T^* = -T_b\,\bigl(1 - \lambda/\mu\bigr).
```

The zero is negative whenever the even mode relaxes more slowly than the energy. If the slowest visible mode is flip-odd instead,
a₂ is linear in β at this order and has no zero. Check against Solomon's equations in the extreme-narrowing limit
(W₀ : W₁ : W₂ = 2 : 3 : 12; `q1_solomon.py`): μ = 2W₁ + 2W₂ = 30 and λ = 4W₁ = 12 (two-spin order) give −1.667; measured, −1.664.

`q5_mirror_formula.py`: like-spin pairs, a random symmetric dipolar tensor plus one-body terms, 600 instances. The formula predicts a zero
in 94% of them, a zero is found in exactly those 94%, and there are no false positives. The relative error in β\* is 6 × 10⁻⁴ at β_b = 0.01,
2.5 × 10⁻³ at 0.1, 2% at 0.3 and 13% at β_b h = 1. At N = 3 the slow visible mode is flip-odd in 98–100% of instances, so as predicted
there is no zero. (The "2-body only" rows in `results/q5_mirror_formula.txt` are the singlet-conserving pairs of Section 2, which have two
steady states and fall outside the formula's assumptions.)

`q6_singlet_pair.py`: a physical pair. Isotropic-tumbling dipolar relaxation (independent baths on the Hermitian parts of T₂q), plus
uncorrelated random fields of strength r on each spin, which let the singlet relax.

| r | λ/μ = T₁/T_slow | Predicted β\*/β_b | Measured at β_b = 0.05 / 0.5 / 1 / 2 |
| --- | --- | --- | --- |
| 0.02 | 0.003 | −1.0032 | −1.0034 / −1.0036 / −1.0069 / −1.0285 |
| 0.1 | 0.077 | −1.0840 | −1.0840 / −1.1088 / −1.2045 / none |
| 0.2 | 0.279 | −1.3876 | −1.3884 / −1.5517 / none / none |
| 0.3 | 0.540 | −2.1728 | −2.1786 / −4.6667 / none / none |
| ≥ 0.5 | 1 (slow mode flip-odd) | none | none |

At small r the slow visible mode is singlet order. The singlet is invariant under every global rotation, so every rotated
equilibrium state, including Pρ_bP = ρ_{−β_b}, carries exactly the equilibrium singlet order. That is the symmetry reason for
T\* → −T_b. Within the thermal family, the start at −T_b is the one member that shares equilibrium's singlet order.

**Relaxation** (trace distance to equilibrium, r = 0.05, β_b ħω = 1, β\* = −1.026 β_b):

| Start | Initial distance | Time to 10⁻³ | Time to 10⁻⁴ |
| --- | --- | --- | --- |
| T\* (the zero) | 0.47 | 168 | 238 |
| −T_b (π pulse on equilibrium) | 0.46 | 848 | 3,117 |
| T = ∞ | 0.28 | 3,892 | 6,266 |
| best hot positive start (T = 1.2 T_b) | 0.05 | 2,660 | 4,861 |

That is 16–20× faster than every hot positive start, from a start farther away. As the threshold goes to zero, the time ratio tends to
the ratio of the two rates (≈ 12). At 10⁻⁵ it is 7.6, because β\* was located on a grid and a small residual overlap remains. Without a
long-lived singlet (r = 0.2) the gain is 1.4–2.1×.

## 5. What a lab would need

- **What works:** two like spins-½ with correlated (dipolar) relaxation, a Zeeman-dominated Hamiltonian and a lattice at
  β_b ħω ≈ 0.1–1. Prepare the spins in equilibrium at temperature |T\*|, apply a π pulse, and let them relax at T_b. Since
  |T\*| = T_b(1 − λ/μ) < T_b, the pre-pulse state must be slightly colder than the bath; alternatively, change the bath temperature
  after the pulse. With long-lived singlet order the preparation is plain inversion recovery at the bath temperature.
  Candidates: electron-spin pairs (biradicals, W-band ESR at 1–4 K, β_b ħω ≈ 1–4.5), or two qubits or ions with an engineered common bath.
- **What fails:**
  - **Room-temperature NMR.** The structure is right, but the slow-mode differences are O(ε²) ~ 10⁻¹⁰.
  - **Single qubits.** There is only one population mode.
  - **Birth–death ladders in energy order** (transmon T₁ cascade, spin-S with Δm = ±1). The second eigenvector of a tridiagonal (Jacobi)
    matrix changes sign exactly once (Sturm), so S = 1 and there is no strong zero at any T; [arXiv:2410.06623](https://arxiv.org/pdf/2410.06623)
    also covers this.
  - **NV centres at room temperature.** β_b ≈ 0 and, with equal rates Ω₊ = Ω₋, S = 1.

## Caveats

- Everything is weak-coupling and Markovian (Davies, Bloch–Redfield, local Lindblad). Strong coupling and memory effects are untested.
- The hot-bath formula is leading order in β_b W. It is 13% off at β_b ħω = 1, and for r ≥ 0.1 the zero disappears by β_b ħω = 2.
- The ensembles are small and hand-built (random tensors, ohmic or Fermi-type spectra). Frequencies of zeros depend on them.
- The π-pulse statistics of Section 3 rest on 1–48 cases per cell.

## Open questions

1. Three or more like spins: the slow visible mode was flip-odd in 98–100% of the instances sampled. Is there a symmetry reason (permutation irreps)?
2. When the energy is not a single mode, β\*/β_b = 2⟨E, v₁⟩/⟨E², v₀⟩ is still computable but not sign-definite. When is it negative?
3. Which real ESR system (a nitroxide biradical, a Gd pair) has measured T₁ and two-spin-order or singlet lifetimes good enough to put a number on T\*?

## Files

| Path | What it is |
| --- | --- |
| `code/qcore.py` | Shared tools: few-qubit operators, Davies / Bloch–Redfield / local Lindblad generators, left eigen-operators, a(β) on the whole line, zeros, level sums |
| `code/q1_solomon.py` | Two dipolar spins in Solomon's rate form; zeros of each mode (uses `../../classical/code/mpemba_core.py`) |
| `code/q2_generic.py` | Random 2–3 qubit systems under three generators; sign rule, visibility, complex slow modes, inversion protocols |
| `code/q3_pipulse.py` | Global π pulse vs the true negative-T Gibbs family as interactions grow (12 processes) |
| `code/q4_zeeman_correlated.py` | Zeeman H with two-body (dipolar-like) baths; where the zeros sit (12 processes) |
| `code/q5_mirror_formula.py` | Test of β\*/β_b = −μ/(μ − λ) on random like-spin pairs (12 processes) |
| `code/q6_singlet_pair.py` | Physical dipolar pair with random fields: the formula, and relaxation curves with speedups |
| `code/results/` | Text output of every run (`q2_N*_local.txt` holds the local-Lindblad rows) |

Run from inside `quantum/code/`, e.g. `python q6_singlet_pair.py`. `q2_generic.py` takes `N n_inst [models]` (for example
`python q2_generic.py 3 600 davies,redfield`). Each script runs in under about 3.5 minutes on 12 cores.
