"""M2: the 'Mpemba likes to hit a wall' model (arXiv:2604.01543), V = (x^2-1)^2 - 0.2x on
[-Lm, Lp], overdamped, bath T = 0.1. On a bounded interval exp(-beta V) is normalisable for
beta < 0 too, so negative-temperature starts exist (prepare in -V, switch to +V).
Map, over (Lm, Lp): zeros of a2 at positive hot T, at negative T, and the forced-rule
prediction sign(l2(top)) != sign(sum l2)."""
import numpy as np, time, sys
from scipy.linalg import eigh_tridiagonal
from concurrent.futures import ProcessPoolExecutor

TB = 0.1; BB = 1 / TB
NX = 1500


def V(x):
    return (x**2 - 1)**2 - 0.2 * x


def slow_mode(Lm, Lp, nx=NX):
    x = np.linspace(-Lm, Lp, nx); dx = x[1] - x[0]
    v = V(x)
    kup = np.exp(-BB * (v[1:] - v[:-1]) / 2) / dx**2      # i -> i+1
    kdn = np.exp(-BB * (v[:-1] - v[1:]) / 2) / dx**2      # i+1 -> i
    diag = np.zeros(nx); diag[:-1] -= kup; diag[1:] -= kdn
    off = np.sqrt(kup * kdn)                               # = 1/dx^2
    lam, W = eigh_tridiagonal(diag, off, select='i', select_range=(nx - 3, nx - 1))
    o = np.argsort(-lam); lam, W = lam[o], W[:, o]
    w = -BB * v; w -= w.max(); pi = np.exp(w); pi /= pi.sum()
    # l2 = W/sqrt(pi) is garbage where pi ~ 1e-275 (the walls, exactly what negative T probes).
    # Instead: inverse iteration on the BACKWARD generator G (entries = local rates only).
    # G l = mu l ;  G[i,i+1] = kup_i, G[i,i-1] = kdn_{i-1}, G[i,i] = -(sum)
    from scipy.linalg import solve_banded
    ab = np.zeros((3, nx))
    ab[0, 1:] = kup                      # superdiagonal G[i, i+1]
    ab[2, :-1] = kdn                     # subdiagonal  G[i+1, i] = rate (i+1) -> i
    mu = lam[1] * (1 + 1e-7)
    ab[1, :] = diag - mu
    l = np.ones(nx)
    for _ in range(3):
        l = solve_banded((1, 1), ab, l); l /= np.abs(l).max()
    # consistency check against the symmetric eigenvector where pi is not tiny
    ok = pi > 1e-12 * pi.max()
    lsym = W[:, 1] / np.sqrt(pi)
    cs = np.corrcoef(l[ok], lsym[ok])[0, 1]
    if abs(cs) < 0.999999:
        print('WARNING consistency', Lm, Lp, cs, flush=True)
    if l[np.argmin(v)] < 0:
        l = -l                                             # convention: l2 > 0 in deep well
    return x, v, lam, l, pi


def a2_curve(l, v, betas):
    X = -np.outer(betas, v); X -= X.max(axis=1, keepdims=True)
    P = np.exp(X)
    return (P @ l) / P.sum(axis=1)


BETAS = np.concatenate([-np.logspace(2, -3, 1500), np.linspace(-1e-3, 1e-3, 21)[1:-1], np.logspace(-3, 2, 1500)])


def analyse(args):
    Lm, Lp = args
    x, v, lam, l, pi = slow_mode(Lm, Lp)
    a = a2_curve(l, v, BETAS)
    sg = np.sign(a)
    idx = np.where(sg[1:] * sg[:-1] < 0)[0]
    z = 0.5 * (BETAS[idx] + BETAS[idx + 1])
    z = z[np.abs(z - BB) > 0.05 * BB]                      # drop trivial zero at beta_b
    neg = z[z < 0]; hotp = z[(z > 0) & (z < BB)]; cold = z[z > BB]
    # weak Mpemba on the positive hot side: extremum of a2 in (0, beta_b)
    m = (BETAS > 0.01) & (BETAS < 0.9 * BB)
    da = np.diff(a[m]); ext_pos = int(np.sum(np.sign(da[1:]) != np.sign(da[:-1])))
    forced = int(np.sign(l[np.argmax(v)]) != np.sign(l.sum()))
    return Lm, Lp, len(neg), len(hotp), len(cold), ext_pos, forced, (neg[0] if len(neg) else np.nan), lam[1], lam[2]


def main():
    t0 = time.time(); r = analyse((1.5, 3.0)); print('bench one point', round(time.time() - t0, 2), 's', r, flush=True)
    Ls = np.round(np.linspace(1.1, 3.0, 20), 3)
    grid = [(a, b) for a in Ls for b in Ls]
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:
        R = list(ex.map(analyse, grid, chunksize=8))
    R = np.array(R)
    np.save('results/m2_grid.npy', R)
    neg, hotp, ext, forced = R[:, 2], R[:, 3], R[:, 5], R[:, 6]
    Lm, Lp = R[:, 0], R[:, 1]
    print(f'grid {len(R)} pts in {time.time()-t0:.1f}s')
    print('forced rule == (odd # neg zeros):', np.mean((neg % 2) == forced))
    for name, sel in [('Lp > Lm (deep-side wall is top)', Lp > Lm), ('Lp < Lm', Lp < Lm), ('Lp == Lm', Lp == Lm)]:
        print(f'{name:34s} n={sel.sum():3d}  P(neg-T zero) {np.mean(neg[sel] > 0):.3f}  P(hot+ zero) {np.mean(hotp[sel] > 0):.3f}  P(hot+ extremum) {np.mean(ext[sel] > 0):.3f}')
    # print a few negative Mpemba temperatures
    print('Lm  Lp  beta*_neg  T*_neg  #neg #hot+ ext+')
    for row in R[::23]:
        print(f'{row[0]:.2f} {row[1]:.2f}  {row[7]: .4f}  {1/row[7] if np.isfinite(row[7]) else np.nan: .3f}  {int(row[2])} {int(row[3])} {int(row[5])}')


if __name__ == '__main__':
    main()
