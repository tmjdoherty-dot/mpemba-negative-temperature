"""M10D: in the wall model the T* start needs an inverted potential of depth |beta*| (Vmax - Vmin) ~ 6.4 k_BT_b
for both L- = 1.5 and 3. Guess: depth ~ the shallow well's equilibrium log-odds ~ beta_b * dV_wells + const.
Vary beta_b at L- = 3, L+ = 6 (and L- = 1.5) and compare with ln(pi_deep/pi_shallow)."""
import numpy as np
from scipy.optimize import brentq
import m2_wall_negT as W
from m2d_paper_check import a2c

for Lm, nx0 in ((1.5, 1500), (3.0, 150000)):
    for bb in (5.0, 10.0, 20.0, 40.0):
        W.BB = bb
        nx = int(nx0 * bb / 10) if Lm == 3.0 else int(1500 * max(1, bb / 10))
        x, v, lam, l, pi = W.slow_mode(Lm, 2 * Lm, nx=nx)
        f = lambda b: W.a2_curve(l, v, np.array([b]))[0]
        bs = np.concatenate([-np.logspace(1, -6, 2000)])
        a = a2c(l, v, bs); s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
        if not len(i):
            print(f'L-={Lm} beta_b={bb}: no negative zero'); continue
        z = brentq(f, bs[i[0]], bs[i[0] + 1], xtol=1e-15)
        depth = abs(z) * (v.max() - v.min())
        shallow = x < 0                                  # left well is the shallow one (V(-1)=+0.2)
        logodds = np.log(pi[~shallow].sum() / pi[shallow].sum())
        print(f'L-={Lm} beta_b={bb:5.1f}: beta*={z:+.5f} depth |beta*|dV = {depth:6.2f} k_BT_b | ln(pi_deep/pi_shallow) = {logodds:6.2f} | '
              f'0.4 beta_b = {0.4*bb:5.1f} | depth - logodds = {depth - logodds:+.2f}', flush=True)
