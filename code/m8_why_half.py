"""M8: why are ~half of weak direct Mpemba extrema shadows of a zero found only at negative T?
Hypothesis: in the energy coordinate u = (U(beta) - Emin)/(Emax - Emin) the hotter zero is ~uniform on
(u_w, 1); negative T is u > u0 (u0 = uniform-state mean energy), so P(only neg) ~ (1 - u0)/(1 - u_w).
Also: characterise the leftovers (weak extremum, no hotter real zero)."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes
from m5b_ensembles import draw

U = np.linspace(-1, 1, 12001)
RAW = np.sinh(U * np.arcsinh(1e4 / 0.01)) * 0.01


def ucoord(E, betas):
    X = -np.outer(betas, E); X -= X.max(axis=1, keepdims=True); P = np.exp(X); P /= P.sum(1, keepdims=True)
    return ((P @ E) - E.min()) / (E.max() - E.min()), P


def batch(args):
    seed, nchain, ens, graph, n, bb = args
    rng = np.random.default_rng(seed); out = []
    BET = np.unique(np.concatenate([RAW, [0.0, bb]]))
    for _ in range(nchain):
        E, R = draw(rng, n, ens, bb, graph)
        lam, L, pi = slow_modes(R, E, bb, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        l = L[:, 1]
        u, P = ucoord(E, BET)
        num = P @ l                                   # = a2 (P normalised)
        s = np.sign(num); i = np.where(s[1:] * s[:-1] < 0)[0]
        z = 0.5 * (BET[i] + BET[i + 1]); z = z[np.abs(z - bb) > 0.02 * bb]
        pos = (BET > 1e-3) & (BET < 0.98 * bb)
        da = np.diff(num); j = np.where(np.sign(da[1:]) != np.sign(da[:-1]))[0] + 1
        ext = BET[j][pos[j]]
        if not len(ext): continue
        bw = ext.min()
        uw = np.interp(bw, BET, u); u0 = np.interp(0.0, BET, u); ub = np.interp(bb, BET, u)
        hot = z[z < bw]
        uz = np.interp(hot, BET, u) if len(hot) else np.array([])
        # leftover diagnostics: a2 on the hot side beyond the extremum
        hs = BET < bw
        a_h = np.abs(num[hs]); amax = np.abs(num[BET == BET[j][pos[j]].min()]).max() if True else 0
        a_end = abs(num[0])                           # beta -> -inf limit (top level average)
        interior_min = np.any((np.diff(np.sign(np.diff(a_h))) > 0))
        out.append((len(hot) > 0, bool(np.any(hot > 0)), bool(np.any(hot < 0)), u0, uw, ub,
                    (uz.min() if len(uz) else np.nan), a_end / max(amax, 1e-300), interior_min))
    return out


if __name__ == '__main__':
    t0 = time.time()
    configs = [(e, g, n, bb) for e, g in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')]
               for n in (6, 10, 20) for bb in (1.0, 3.0, 10.0)]
    jobs = [(77000 + 50 * c + k, 250, *cfg) for c, cfg in enumerate(configs) for k in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    print(f'{len(jobs)} batches, {time.time()-t0:.0f}s\n')
    print(f'{"ensemble":12s} {"graph":6s} {"n":>3s} {"b_b":>4s} {"Nweak":>6s} | {"obs only-neg":>12s} {"pred (1-u0)/(1-uw)":>18s} | {"Rolle":>5s} | u0   uw   ub | leftovers: n, end/max |a2| (vs Rolle), interior-min frac')
    allrows = []
    for c, cfg in enumerate(configs):
        A = [r for b in res[12 * c:12 * (c + 1)] for r in b]
        if not A: continue
        A = np.array(A, dtype=float)
        rolle, posz, negz, u0, uw, ub, uz, rend, intmin = A.T
        rolle = rolle.astype(bool); posz = posz.astype(bool); negz = negz.astype(bool)
        only = rolle & negz & ~posz
        pred = np.mean((1 - u0) / (1 - uw))
        left = ~rolle
        allrows.append((cfg, only.mean(), pred, rolle.mean(), left.sum(), np.median(rend[left]) if left.any() else np.nan,
                        np.median(rend[rolle]), np.mean(intmin[left]) if left.any() else np.nan, np.mean(intmin[rolle])))
        print(f'{cfg[0]:12s} {cfg[1]:6s} {cfg[2]:3d} {cfg[3]:4.0f} {len(A):6d} | {only.mean():12.3f} {pred:18.3f} | {rolle.mean():5.3f} | '
              f'{u0.mean():.2f} {uw.mean():.2f} {ub.mean():.2f} | {left.sum():4d}, {allrows[-1][5]:.3f} (vs {allrows[-1][6]:.3f}), '
              f'{allrows[-1][7]:.2f} (vs {allrows[-1][8]:.2f})', flush=True)
    R = np.array([(r[1], r[2]) for r in allrows])
    print(f'\nobserved vs predicted only-neg across {len(R)} configs: corr {np.corrcoef(R.T)[0,1]:.3f}, '
          f'mean |obs - pred| {np.mean(np.abs(R[:,0]-R[:,1])):.3f}, max {np.max(np.abs(R[:,0]-R[:,1])):.3f}')
    np.save('results/m8_rows.npy', np.array(allrows, dtype=object), allow_pickle=True)
