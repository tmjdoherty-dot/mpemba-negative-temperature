"""M10b: committor picture for the top state's sign at cold baths.
A = most 'overpopulated-side' state (argmax s_c * l2), B = ground state. q(x) = P(hit A before B) (exact).
Two-value slow mode: l2 ~ l(B) + (l(A) - l(B)) q  -> sign l2(x) = s_c iff q(x) > q* = l(B)/(l(B) - l(A)).
Predictions: (i) committor sign for the top state matches the true sign more often as beta_b grows,
(ii) q* shrinks (~ equilibrium share of A), (iii) P(q(top) > q*) tracks P(top on the overpopulated side)."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes
from m5b_ensembles import draw

U = np.linspace(-1, 1, 12001)
RAW = np.sinh(U * np.arcsinh(1e4 / 0.01)) * 0.01


def committor(R, iA, iB):
    """q = P(hit A before B); backward generator G[i,j] = rate i->j = R[j,i]."""
    n = R.shape[0]; G = R.T.copy()
    free = np.array([k for k in range(n) if k not in (iA, iB)])
    q = np.zeros(n); q[iA] = 1.0
    if len(free):
        M = G[np.ix_(free, free)]; rhs = -G[free, iA]
        q[free] = np.linalg.solve(M, rhs)
    return np.clip(q, 0, 1)


def batch(args):
    seed, nchain, ens, graph, n, bb = args
    rng = np.random.default_rng(seed); out = []
    BET = np.unique(np.concatenate([RAW, [0.0, bb]]))
    for _ in range(nchain):
        E, R = draw(rng, n, ens, bb, graph)
        lam, L, pi = slow_modes(R, E, bb, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        l = L[:, 1]
        iB = int(np.argmin(E))
        if l[iB] < 0: l = -l
        X = -np.outer(BET, E); X -= X.max(axis=1, keepdims=True); P = np.exp(X); P /= P.sum(1, keepdims=True)
        a = P @ l
        pos = np.where((BET > 0) & (BET < 0.98 * bb))[0]
        kc = pos[np.argmax(np.abs(a[pos]))]; hotpos = pos[pos < kc]
        if not len(hotpos) or np.abs(a[hotpos]).min() > (1 - 1e-3) * abs(a[kc]): continue
        s_c = np.sign(a[kc])
        iA = int(np.argmax(s_c * l))
        if iA == iB: continue
        try:
            q = committor(R, iA, iB)
        except np.linalg.LinAlgError:
            out.append(None); continue
        qstar = l[iB] / (l[iB] - l[iA])                       # threshold where the two-value l2 changes sign
        tops = np.where(np.abs(E - E.max()) < 1e-12)[0]; t = tops[0]
        s_top = np.sign(l[tops].sum())
        pred_top = s_c if q[t] > qstar else -s_c
        two_val = np.mean(np.sign(l[q > qstar] ) == s_c) if np.any(q > qstar) else np.nan
        recon = np.corrcoef(l, l[iB] + (l[iA] - l[iB]) * q)[0, 1]
        out.append((s_top == s_c, pred_top == s_top, q[t] > qstar, qstar, pi[iA] / (pi[iA] + pi[iB]), recon, q[t]))
    return out


if __name__ == '__main__':
    t0 = time.time()
    configs = [(e, g, 10, float(bb)) for e, g in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')] for bb in (1, 3, 10, 30)]
    jobs = [(111000 + 50 * c + k, 250, *cfg) for c, cfg in enumerate(configs) for k in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    print(f'{time.time()-t0:.0f}s')
    print(f'{"ensemble":12s} {"b_b":>4s} {"weak":>5s} | P(stop=sc)  P(q_top>q*) | committor predicts sign l2(top) | median q*  median pi_A/(pi_A+pi_B) | corr(l2, two-value committor fit) | median q(top)')
    for c, cfg in enumerate(configs):
        rows = [r for b in res[12 * c:12 * (c + 1)] for r in b]
        skipped = sum(r is None for r in rows)
        A = np.array([r for r in rows if r is not None], dtype=float)
        if not len(A): continue
        print(f'{cfg[0]:12s} {cfg[3]:4.0f} {len(A):5d} | {A[:,0].mean():10.3f} {A[:,2].mean():12.3f} | {A[:,1].mean():31.3f} | '
              f'{np.median(A[:,3]):9.2e} {np.median(A[:,4]):24.2e} | {np.median(A[:,5]):33.3f} | {np.median(A[:,6]):.3f}', flush=True)
