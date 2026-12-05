"""M10: (A) basin-label test for cold baths, (B) sharper speed limits, (C) S for Metropolis/complete graph.
Definitions as locked in mpemba_negT.md."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes, energy_resolved, sign_changes
from m5b_ensembles import draw, adjacency

U = np.linspace(-1, 1, 12001)
RAW = np.sinh(U * np.arcsinh(1e4 / 0.01)) * 0.01


def drain_map(E, R):
    """steepest energy descent along edges (K[i,j] = R[j,i] > 0) to a local minimum."""
    n = len(E); K = R.T.copy(); np.fill_diagonal(K, 0)
    nxt = np.arange(n)
    for i in range(n):
        nb = np.where(K[i] > 0)[0]
        lower = nb[E[nb] < E[i]]
        if len(lower): nxt[i] = lower[np.argmin(E[lower])]
    m = nxt.copy()
    for _ in range(n):
        m = nxt[m]
    return m


def certs(P, BET, i0, kc, E, l, a):
    """returns coverage flags for: sharp sigma*sigma, Cov0+curvature (K=1), piecewise K=2,4,8,16."""
    W = E.max() - E.min(); dl = l.max() - l.min(); C3 = dl * W**2 / 4      # |kappa(l,E,E)| bound
    seg = np.arange(i0, kc + 1); b = BET[seg]
    mE = P[seg] @ E; sdE = np.sqrt(np.maximum(P[seg] @ E**2 - mE**2, 0))
    sdl = np.sqrt(np.maximum(P[seg] @ l**2 - a[seg]**2, 0))
    target = abs(a[kc]); bc = BET[kc]
    out = [np.trapz(sdE * sdl, b) < target]

    def cov_at(beta):
        x = -beta * E; x -= x.max(); p = np.exp(x); p /= p.sum()
        return p @ (l * E) - (p @ l) * (p @ E)
    for K in (1, 2, 4, 8, 16):
        h = bc / K
        tot = sum(h * abs(cov_at(j * h)) + h * h * C3 / 2 for j in range(K))
        out.append(tot < target)
    return out


def batch(args):
    seed, nchain, ens, graph, n, bb = args
    rng = np.random.default_rng(seed); out = []
    BET = np.unique(np.concatenate([RAW, [0.0, bb]])); i0 = np.searchsorted(BET, 0.0)
    for _ in range(nchain):
        E, R = draw(rng, n, ens, bb, graph)
        lam, L, pi = slow_modes(R, E, bb, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        l = L[:, 1]
        if l[np.argmin(E)] < 0: l = -l
        X = -np.outer(BET, E); X -= X.max(axis=1, keepdims=True); P = np.exp(X); P /= P.sum(1, keepdims=True)
        a = P @ l
        pos = np.where((BET > 0) & (BET < 0.98 * bb))[0]
        kc = pos[np.argmax(np.abs(a[pos]))]; hotpos = pos[pos < kc]
        if not len(hotpos) or np.abs(a[hotpos]).min() > (1 - 1e-3) * abs(a[kc]): continue
        top = int(np.argmax(E))
        s_top = np.sign(l[np.abs(E - E.max()) < 1e-12].sum()); s_c = np.sign(a[kc])
        dm = drain_map(E, R); side = np.sign(l[dm])
        label_agree = np.mean(np.sign(l) == side)
        f_overpop = np.mean(side == s_c)                    # fraction of states draining to the s_c side
        top_side = side[top]
        out.append((s_top == s_c, top_side == s_c, np.sign(l[top]) == top_side, label_agree, f_overpop,
                    s_c == -1, *certs(P, BET, i0, kc, E, l, a)))
    return out


def s_check(args):
    seed, nchain, bb = args
    rng = np.random.default_rng(seed); S = []
    for _ in range(nchain):
        E, R = draw(rng, 10, 'metro', bb, 'full')
        lam, L, pi = slow_modes(R, E, bb, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        Eg, c = energy_resolved(L[:, 1], E); S.append(sign_changes(c))
    return S


if __name__ == '__main__':
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:
        Ss = [s for r in ex.map(s_check, [(500 + k, 250, bb) for k in range(6) for bb in (1.0, 3.0, 10.0)]) for s in r]
    Ss = np.array(Ss)
    print(f'(C) Metropolis, complete graph, n = 10: {len(Ss)} chains, S = 1 in {np.mean(Ss == 1):.4f}; S values {np.unique(Ss)}  [{time.time()-t0:.0f}s]\n')
    configs = [(e, g, 10, float(bb)) for e, g in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')] for bb in (1, 3, 10, 30)]
    jobs = [(111000 + 50 * c + k, 250, *cfg) for c, cfg in enumerate(configs) for k in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    print(f'{time.time()-t0:.0f}s')
    print(f'{"ensemble":12s} {"b_b":>4s} {"weak":>5s} | P(stop=sc) P(drain-top=sc) mean f(states->sc side) | sign l(top)=its basin  basin-label agree  s_c=meta side | '
          f'cert: sharp  K=1  K=2  K=4  K=8  K=16')
    for c, cfg in enumerate(configs):
        A = np.array([r for b in res[12 * c:12 * (c + 1)] for r in b], dtype=float)
        if not len(A): continue
        print(f'{cfg[0]:12s} {cfg[3]:4.0f} {len(A):5d} | {A[:,0].mean():10.3f} {A[:,1].mean():15.3f} {A[:,4].mean():27.3f} | '
              f'{A[:,2].mean():21.3f} {A[:,3].mean():18.3f} {A[:,5].mean():14.3f} | '
              + '  '.join(f'{A[:,k].mean():.3f}' for k in range(6, 12)), flush=True)
