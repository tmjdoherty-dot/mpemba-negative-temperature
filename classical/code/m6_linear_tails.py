"""M6: Sane & Bechhoefer (arXiv:2609.32871) linear-tail double well, no walls.
U0 = Eb (1-x^2)^2 + dE/2 x, C1-joined to linear tails (slope F on one side, f F on the other).
Paper (Figs 3/7): f = 0.3, dE = 0.6, Eb = 2 (units k_B T_b), reports a2 = 0 at T_h ~ 12 T_b and the
weak onset T_w ~ 3 T_b. F_max unspecified there (50 in their analytic version)."""
import numpy as np, sys, time
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq

Eb, dE, f, F = 2.0, 0.6, 0.3, 50.0
TB = 1.0; BB = 1.0


def U0(x): return Eb * (1 - x**2)**2 + 0.5 * dE * x
def dU0(x): return 4 * Eb * (x**3 - x) + 0.5 * dE


def potential(x, sl_left, sl_right):
    """C1 join: left tail slope -sl_left (rising to the left), right tail slope +sl_right."""
    xl = brentq(lambda y: dU0(y) + sl_left, -5, -1.0)
    xr = brentq(lambda y: dU0(y) - sl_right, 1.0, 5)
    V = U0(x)
    V = np.where(x < xl, U0(xl) - sl_left * (x - xl), V)
    V = np.where(x > xr, U0(xr) + sl_right * (x - xr), V)
    return V, xl, xr


def slow_mode(x, V, bb=BB):
    nx = len(x); dx = x[1] - x[0]
    kup = np.exp(-bb * (V[1:] - V[:-1]) / 2) / dx**2
    kdn = np.exp(-bb * (V[:-1] - V[1:]) / 2) / dx**2
    diag = np.zeros(nx); diag[:-1] -= kup; diag[1:] -= kdn
    lam = eigh_tridiagonal(diag, np.sqrt(kup * kdn), eigvals_only=True, select='i',
                           select_range=(nx - 3, nx - 1))[::-1]
    ab = np.zeros((3, nx)); ab[0, 1:] = kup; ab[2, :-1] = kdn; ab[1] = diag - lam[1] * (1 + 1e-7)
    l = np.ones(nx)
    for _ in range(4):
        l = solve_banded((1, 1), ab, l); l /= np.abs(l).max()
    if l[np.argmin(V)] < 0: l = -l
    return lam, l


def a2(l, V, betas, dx):
    X = -np.outer(betas, V); X -= X.max(axis=1, keepdims=True)
    P = np.exp(X)
    return (P @ l) / P.sum(axis=1)


def analyse(sl_left, sl_right, Xl, Xr, dx=0.002, betas=None, label=''):
    x = np.arange(-Xl, Xr + dx / 2, dx)
    V, xl, xr = potential(x, sl_left, sl_right)
    lam, l = slow_mode(x, V)
    if betas is None:
        betas = np.concatenate([-np.logspace(1, -3, 800), np.logspace(-3, np.log10(0.98 * BB), 1600)])
    a = a2(l, V, betas, dx)
    s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (betas[i] + betas[i + 1])
    da = np.diff(a); j = np.where(np.sign(da[1:]) != np.sign(da[:-1]))[0] + 1
    ext = betas[j]
    print(f'{label:34s} slopes L/R {sl_left:5.1f}/{sl_right:5.1f} dom [{-Xl},{Xr}] n={len(x)} '
          f'lam2 {-lam[1]:.4e} lam3 {-lam[2]:.3f} | zeros T: ' + ', '.join(f'{1/b:+.3f}' for b in z) +
          ' | extrema T: ' + ', '.join(f'{1/b:+.3f}' for b in ext) +
          f' | top wall: {"L" if V[0] > V[-1] else "R"}', flush=True)
    return z, ext, a, betas


if __name__ == '__main__':
    t0 = time.time()
    # orientation A: steep tail on the SHALLOW side (right, since +dE/2 x raises the right well)
    analyse(f * F, F, 40, 20, label='A: steep on shallow (right)')
    # orientation B: steep tail on the deep (left) side
    analyse(F, f * F, 20, 40, label='B: steep on deep (left)')
    print(f'{time.time()-t0:.1f}s')
