"""M2d: wall paper, L+ = 2 L-, T_b = 0.1. For a range of L-, compute the weak-effect temperature T_M
(extremum of a2) and the negative-T zero T*. Which L- gives the paper's T_M = 24? Does
beta_M follow C1 ln(C2 L)/L^4 (their Eq. 13)? Is the far (deep-side) wall the global maximum?"""
import numpy as np, time
from scipy.optimize import brentq, minimize_scalar
from concurrent.futures import ProcessPoolExecutor
import m2_wall_negT as W


def a2c(l, v, bs, chunk=20):
    return np.concatenate([W.a2_curve(l, v, bs[i:i + chunk]) for i in range(0, len(bs), chunk)])


def one(Lm):
    Lp = 2 * Lm
    Vmax_step = 0.25                                  # beta_b * dV per lattice step
    vprime = 4 * Lp**3
    nx = int(min(4e6, max(3000, (Lp + Lm) * W.BB * vprime / Vmax_step)))
    x, v, lam, l, pi = W.slow_mode(Lm, Lp, nx=nx)
    f = lambda b: W.a2_curve(l, v, np.array([b]))[0]
    bs = np.concatenate([-np.logspace(1, -6, 700), np.logspace(-6, np.log10(0.95 * W.BB), 900)])
    a = a2c(l, v, bs)
    s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
    zs = [brentq(f, bs[k], bs[k + 1], xtol=1e-13) for k in i]
    zs = [z for z in zs if abs(z - W.BB) > 0.05 * W.BB]
    da = np.diff(a); j = np.where(np.sign(da[1:]) != np.sign(da[:-1]))[0] + 1
    ext = []
    for k in j:
        r = minimize_scalar(lambda b: -abs(f(b)), bracket=(bs[k - 1], bs[k], bs[k + 1]))
        ext.append(r.x)
    top_is_deep = W.V(Lp) > W.V(-Lm)
    return Lm, nx, zs, ext, top_is_deep, W.V(Lp), W.V(-Lm)


if __name__ == '__main__':
    Ls = [1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6]
    t0 = time.time()
    with ProcessPoolExecutor(6) as ex:
        out = list(ex.map(one, Ls))
    print(f'{time.time()-t0:.0f}s')
    rows = []
    for Lm, nx, zs, ext, deep, vp, vm in out:
        bM = [e for e in ext if 0 < e < W.BB]; zneg = [z for z in zs if z < 0]; zpos = [z for z in zs if z > 0]
        print(f'L-={Lm:4.2f} L+={2*Lm:4.2f} nx={nx:8d} V(L+)={vp:9.2f} V(-L-)={vm:6.2f} deep-wall-top={deep} | '
              f'T_M (weak) {", ".join(f"{1/b:.3f}" for b in bM) or "-"} | T* (neg zero) {", ".join(f"{1/z:.3f}" for z in zneg) or "-"} '
              f'| pos zeros {", ".join(f"{1/z:.3f}" for z in zpos) or "-"} | extrema at beta<0: {", ".join(f"{1/e:.2f}" for e in ext if e < 0) or "-"}', flush=True)
        if bM: rows.append((Lm, bM[0], zneg[0] if zneg else np.nan))
    R = np.array(rows)
    L, bM = R[:, 0], R[:, 1]
    # fit beta_M = C1 ln(C2 L) / L^4  ->  beta_M L^4 = C1 ln L + C1 ln C2  (linear in ln L)
    A = np.vstack([np.log(L), np.ones_like(L)]).T
    c, res, *_ = np.linalg.lstsq(A, bM * L**4, rcond=None)
    print(f'\nfit beta_M L^4 = {c[0]:.4f} ln L + {c[1]:.4f}  (C1 = {c[0]:.4f}, C2 = {np.exp(c[1]/c[0]):.4f}); '
          f'rms rel resid {np.sqrt(np.mean(((A@c)/(bM*L**4)-1)**2)):.3f}')
    # L- giving T_M = 24
    TM = 1 / bM
    if TM.min() < 24 < TM.max():
        Lstar = np.interp(np.log(24), np.log(TM), L)
        Tst = np.interp(Lstar, L, 1 / R[:, 2])
        print(f'T_M = 24 at L- ~ {Lstar:.3f} (L+ = {2*Lstar:.3f}); there T* ~ {Tst:.3f}')
