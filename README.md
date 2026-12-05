# The Mpemba effect past infinite temperature

Author: Thomas Doherty, with computational and Theory assistance from Claude (Anthropic)

In the Markovian Mpemba effect, a hotter start relaxes faster because it barely excites the slowest relaxation mode.
The overlap with that mode, a₂, is usually scanned from the bath temperature up to T = +∞, and the scan stops there.
In inverse temperature β = 1/T the Gibbs family continues smoothly through β = 0 (T = ±∞) into β < 0. That is negative
temperature: inverted populations, hotter than infinite temperature. It exists whenever the energy is bounded (spins,
lattice systems, a colloid between walls).

This repository follows a₂ along that whole line, in three parts.

## [`classical/`](classical/README.md): Mpemba zeros on the whole β line
Markov chains and overdamped Langevin dynamics.
- **Rules for the zeros.** A sign rule and a sign-change bound fix how many zeros of a₂ (strong Mpemba temperatures)
  lie at negative T.
- **Two papers, one zero pair.** The weak effect in the walled double well
  ([arXiv:2604.01543](https://arxiv.org/abs/2604.01543)) is forced, by Rolle's theorem, by a hidden zero at negative
  temperature. The linear-tail result ([arXiv:2609.32871](https://arxiv.org/abs/2609.32871)) is the same zero pair
  after it has moved through T = ∞.
- **Random chains.** The point behind a weak effect usually lies at negative temperature (77–91% of cases).
- **Faster relaxation.** Starting at the hidden zero can relax about 10⁴× faster than any positive-temperature start.

## [`quantum/`](quantum/README.md): negative spin temperatures under Lindblad dynamics
- **Exact carry-over.** The β-line picture holds unchanged for thermal starts under any linear generator.
- **A closed form.** For Zeeman spins with dipolar-type relaxation, the zero sits at T\* = −T_b(1 − λ/μ).
- **Singlet order.** With long-lived singlet order, a π pulse on the equilibrium state is almost exactly the Mpemba
  start.

## [`no_mpemba_theorems/`](no_mpemba_theorems/README.md): do no-Mpemba theorems survive negative temperature?
- **What survives.** Exclusions built on a total order, such as symmetric single wells, hold at every real temperature.
- **What breaks.** Exclusions that need the FKG inequality on a partial order can fail. In the strong-field
  ferromagnetic Ising model and a cooperatively coupled 2D Brownian well, a nonmonotone a₂ is rigorously impossible at
  every positive temperature but appears at negative temperature.
- **What stays forbidden.** The strong effect (a zero of a₂) remains impossible at every temperature.
- **Mechanism.** The fast degrees of freedom screen the slow one's field. At the edge of the class, T = −0 and T = ∞
  look the same to the slow degree of freedom, and that forces a turning point.

## Layout

| Path | Contents |
|---|---|
| `classical/` | README, code (`mpemba_core.py`, `m1`–`m10`), results, working notes |
| `quantum/` | README, code (`qcore.py`, `q1`–`q6`), results |
| `no_mpemba_theorems/` | README, code (`nc_core.py`, `n1`–`n13`, Modal runners), results, working notes |

Python 3.11 with NumPy and SciPy. Each folder's README says how to run its scripts.
