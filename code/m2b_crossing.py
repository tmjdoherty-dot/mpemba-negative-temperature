"""M2b: does the negative-T start actually win? Integrate the forward master equation (BDF,
sparse) from Gibbs starts at beta* (the negative-T zero of a2), other negative betas, beta=0,
and positive T, and track the L1 distance to equilibrium."""
import numpy as np, time
from scipy.sparse import diags
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from m2_wall_negT import slow_mode, a2_curve, BB, V

Lm, Lp = 1.5, 3.0
x, v, lam, l, pi = slow_mode(Lm, Lp)
dx = x[1] - x[0]; nx = len(x)
f = lambda b: a2_curve(l, v, np.array([b]))[0]
bstar = brentq(f, -0.5, -0.02, xtol=1e-14)
print(f'lambda2 = {-lam[1]:.4e}, lambda3 = {-lam[2]:.3f}, beta* = {bstar:.6f}, T* = {1/bstar:.4f}')

kup = np.exp(-BB * (v[1:] - v[:-1]) / 2) / dx**2
kdn = np.exp(-BB * (v[:-1] - v[1:]) / 2) / dx**2
d = np.zeros(nx); d[:-1] -= kup; d[1:] -= kdn
R = diags([d, kdn, kup], [0, 1, -1], format='csc')   # dp_j/dt: R[j,j+1] = rate (j+1)->j = kdn_j ; R[j+1,j] = kup_j


def gibbs(b):
    w = -b * v; w -= w.max(); p = np.exp(w); return p / p.sum()


starts = {f'T*={1/bstar:.2f} (neg, a2=0)': bstar, 'T=-5': -0.2, 'T=-20': -0.05, 'T=+inf': 0.0,
          'T=24 (paper T_M)': 1 / 24, 'T=1': 1.0, 'T=0.3': 1 / 0.3}
from scipy.linalg import expm
Rd = R.toarray()
t0 = 1e-6
P0 = np.stack([gibbs(b) for b in starts.values()], axis=1)
print('a2 at each start:', {k: f'{f(b):+.3e}' for k, b in starts.items()}, flush=True)
tt = time.time()
ts, Ds = [0.0], [np.abs(P0 - pi[:, None]).sum(axis=0)]
for base in (t0, 1.5 * t0):
    E = expm(Rd * base); t = base
    while t < 6 / -lam[1]:
        P = E @ P0
        ts.append(t); Ds.append(np.abs(P - pi[:, None]).sum(axis=0))
        E = E @ E; t *= 2
o = np.argsort(ts); ts = np.array(ts)[o]; Ds = np.array(Ds)[o]
print(f'expm doubling done in {time.time()-tt:.1f}s; mass check', (E @ P0).sum(axis=0)[:3])
names = list(starts)
np.savez('results/m2b_curves.npz', ts=ts, D=Ds, names=np.array(names))
print('\n      t     ' +' '.join(f'{k[:13]:>13s}' for k in names))
for i in range(len(ts)):
    print(f'{ts[i]:10.3e} ' + ' '.join(f'{Ds[i, j]:13.3e}' for j in range(len(names))))
