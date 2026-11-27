"""M9: (A) why Rolle coverage drops for cold baths, (B) a speed-limit certificate for the sign surviving
through T = inf.  Definitions fixed (see mpemba_negT.md 'Definitions'):
 weak direct effect: T_c = argmax |a2| on beta in (0, 0.98 beta_b); some hotter positive start has
   |a2| <= (1 - 1e-3)|a2(T_c)|.
 strong zero: a real zero of a2 other than beta_b.   dip: hot-side minimum of |a2| that is not a zero.
 Certificate: da2/dbeta = -Cov_beta(l2, E), |Cov| <= sd_E sd_l, so if I = int_0^{beta_c} sd_E sd_l dbeta
   < |a2(beta_c)| there is no zero in [0, beta_c] (theorem). Cruder: beta_c W (max l - min l)/4."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import spearmanr
from mpemba_core import slow_modes
from m5b_ensembles import draw

U = np.linspace(-1, 1, 12001)
RAW = np.sinh(U * np.arcsinh(1e4 / 0.01)) * 0.01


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
        s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
        z = 0.5 * (BET[i] + BET[i + 1]); z = z[np.abs(z - bb) > 0.02 * bb]
        hot = z[z < BET[kc]]
        top = np.abs(E - E.max()) < 1e-12
        s_top = np.sign(l[top].sum()); s_c = np.sign(a[kc]); s_0 = np.sign(a[i0])
        beyond = int(np.sign(a[0]) != s_top)                      # a zero beyond |beta| = 1e4 ?
        # certificate on [0, beta_c]
        seg = np.arange(i0, kc + 1); b = BET[seg]
        mE = P[seg] @ E; sdE = np.sqrt(np.maximum(P[seg] @ E**2 - mE**2, 0))
        sdl = np.sqrt(np.maximum(P[seg] @ l**2 - a[seg]**2, 0))
        I = np.trapz(sdE * sdl, b)
        W = E.max() - E.min()
        crude = BET[kc] * W * (l.max() - l.min()) / 4
        rho = spearmanr(E, l).correlation
        out.append((len(hot) > 0, bool(np.any(hot > 0)), bool(np.any(hot < 0)), s_top, s_c, s_0, beyond,
                    I < abs(a[kc]), crude < abs(a[kc]), rho))
    return out


if __name__ == '__main__':
    t0 = time.time()
    bbs = [1, 2, 3, 5, 10, 20, 30]
    configs = [(e, g, 10, float(bb)) for e, g in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')] for bb in bbs]
    jobs = [(99000 + 50 * c + k, 250, *cfg) for c, cfg in enumerate(configs) for k in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    print(f'{time.time()-t0:.0f}s\n')
    print(f'{"ensemble":12s} {"b_b":>4s} {"weak":>5s} | {"Rolle":>5s} {"onlyneg":>7s} {"left":>5s} | P(stop=sc) P(stop=sc|left) beyond-grid(left) | '
          f'P(s0=sc) cert(sharp) cert(crude) cert=>s0=sc | rho(E,l2)')
    for c, cfg in enumerate(configs):
        A = [r for b in res[12 * c:12 * (c + 1)] for r in b]
        if not A: continue
        A = np.array(A, dtype=float)
        rolle, posz, negz, st, sc, s0, beyond, cs, cc, rho = A.T
        rolle = rolle > 0; posz = posz > 0; negz = negz > 0; cs = cs > 0; cc = cc > 0
        left = ~rolle; only = rolle & negz & ~posz
        print(f'{cfg[0]:12s} {cfg[3]:4.0f} {len(A):5d} | {rolle.mean():5.3f} {only.mean():7.3f} {left.mean():5.3f} | '
              f'{np.mean(st == sc):10.3f} {np.mean(st[left] == sc[left]) if left.any() else np.nan:14.3f} {int(beyond[left].sum()):5d} | '
              f'{np.mean(s0 == sc):8.3f} {cs.mean():11.3f} {cc.mean():11.3f} {np.mean(s0[cs] == sc[cs]) if cs.any() else np.nan:11.3f} | {np.median(rho):+.2f}', flush=True)
