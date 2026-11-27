"""M2c: speedup of the T* (negative-T, a2 = 0) start as a function of the threshold eps, against the
BEST positive-T start (min time over all hot starts with T >= T_min), plus the lambda3/lambda2 limit."""
import numpy as np, time
from scipy.linalg import expm
from scipy.optimize import brentq
from m2_wall_negT import slow_mode, a2_curve, BB

Lm, Lp = 1.5, 3.0
x, v, lam, l, pi = slow_mode(Lm, Lp)
dx = x[1] - x[0]; nx = len(x)
fa = lambda b: a2_curve(l, v, np.array([b]))[0]
bstar = brentq(fa, -0.5, -0.02, xtol=1e-14)
kup = np.exp(-BB * (v[1:] - v[:-1]) / 2) / dx**2
kdn = np.exp(-BB * (v[:-1] - v[1:]) / 2) / dx**2
d = np.zeros(nx); d[:-1] -= kup; d[1:] -= kdn
R = np.diag(d) + np.diag(kdn, 1) + np.diag(kup, -1)


def gibbs(b):
    w = -b * v; w -= w.max(); p = np.exp(w); return p / p.sum()


# hot positive starts: T from 1.05 T_b to infinity (beta from 0.95 beta_b down to 0), dense
bpos = np.concatenate([np.linspace(0.95 * BB, 0.5 * BB, 30), np.logspace(np.log10(0.5 * BB), -3, 50), [0.0]])
starts = np.concatenate([[bstar], bpos])
P0 = np.stack([gibbs(b) for b in starts], axis=1)
t0 = 1e-6; sub = 8
tt = time.time()
ts, Ds = [0.0], [np.abs(P0 - pi[:, None]).sum(0)]
for k in range(sub):
    base = t0 * 2 ** (k / sub); E = expm(R * base); t = base
    while t < 8 / -lam[1]:
        Pt = E @ P0; ts.append(t); Ds.append(np.abs(Pt - pi[:, None]).sum(0)); E = E @ E; t *= 2
o = np.argsort(ts); ts = np.array(ts)[o]; Ds = np.array(Ds)[o]
print(f'expm grid done {time.time()-tt:.0f}s; lambda2 {-lam[1]:.4e} lambda3 {-lam[2]:.3f} ratio {lam[2]/lam[1]:.0f}; T* = {1/bstar:.3f}')


def t_eps(D, eps):
    """first time D(t) <= eps (log-log interpolation)."""
    i = np.argmax(D <= eps)
    if D[i] > eps: return np.inf
    if i == 0: return 0.0
    lt0, lt1 = np.log(max(ts[i - 1], 1e-12)), np.log(ts[i]); ld0, ld1 = np.log(D[i - 1]), np.log(D[i])
    return float(np.exp(lt0 + (np.log(eps) - ld0) * (lt1 - lt0) / (ld1 - ld0)))


Tpos = np.where(bpos > 0, 1 / np.maximum(bpos, 1e-300), np.inf)
print(f'initial L1 distance: T* {Ds[0,0]:.3f}; positive starts {Ds[0,1:].min():.3f}..{Ds[0,1:].max():.3f} (T = inf: {Ds[0,-1]:.3f})')
print('\n eps    t(T*)    | best positive start with T >= Tmin: time (which T) and speedup')
for eps in (0.3, 0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
    ts_star = t_eps(Ds[:, 0], eps)
    line = f'{eps:7.0e} {ts_star:9.3e} |'
    for Tmin in (1.05 * 0.1, 2 * 0.1, 10 * 0.1):
        sel = np.where(Tpos >= Tmin - 1e-12)[0]
        times = np.array([t_eps(Ds[:, 1 + j], eps) for j in sel])
        jb = np.argmin(times)
        line += f'  T>={Tmin:.2f}: {times[jb]:9.3e} (T={Tpos[sel[jb]]:.3g}) x{times[jb]/ts_star:8.1f}'
    print(line)
print(f'\nasymptotic speedup (eps -> 0) = lambda3/lambda2 = {lam[2]/lam[1]:.0f}')
