"""M8b: noise-proof weak effect + the coin-flip test.
Weak direct effect (Lu-Raz form): with beta_c = argmax |a2| on (0, beta_b), some hotter positive-T start
has |a2| <= (1 - 1e-3)|a2(beta_c)|. Rolle-explained if a real zero exists at beta < beta_c.
Coin test: with one hotter zero, it is at negative T iff sign a2(0) == sign a2(beta_c).
Leftovers: where |a2| is smallest on the hot side (positive T / negative T / the T = -0 end) and how deep."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes
from m5b_ensembles import draw

U = np.linspace(-1, 1, 12001)
RAW = np.sinh(U * np.arcsinh(1e4 / 0.01)) * 0.01


def batch(args):
    seed, nchain, ens, graph, n, bb = args
    rng = np.random.default_rng(seed); out = []
    BET = np.unique(np.concatenate([RAW, [0.0, bb]]))
    i0 = np.searchsorted(BET, 0.0)
    for _ in range(nchain):
        E, R = draw(rng, n, ens, bb, graph)
        lam, L, pi = slow_modes(R, E, bb, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        l = L[:, 1]
        X = -np.outer(BET, E); X -= X.max(axis=1, keepdims=True); P = np.exp(X); P /= P.sum(1, keepdims=True)
        a = P @ l
        pos = np.where((BET > 0) & (BET < 0.98 * bb))[0]
        kc = pos[np.argmax(np.abs(a[pos]))]
        hotpos = pos[pos < kc]
        if not len(hotpos): continue
        if np.abs(a[hotpos]).min() > (1 - 1e-3) * abs(a[kc]): continue           # no weak effect
        s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
        z = 0.5 * (BET[i] + BET[i + 1]); z = z[np.abs(z - bb) > 0.02 * bb]
        hot = z[z < BET[kc]]
        W = E.max() - E.min()
        top = np.where(np.abs(E - E.max()) < 1e-12)[0]
        s_top = np.sign(l[top].sum()); s_c = np.sign(a[kc]); s_0 = np.sign(a[i0])
        rolle = len(hot) > 0
        # leftover: where is min |a2| on the hot side beyond beta_c (indices < kc)?
        hs = np.arange(kc); km = hs[np.argmin(np.abs(a[hs]))]
        where = 'end' if km < 5 else ('neg' if BET[km] < 0 else 'pos')
        depth = np.abs(a[km]) / abs(a[kc])
        out.append((rolle, len(hot), bool(np.any(hot > 0)), bool(np.any(hot < 0)), s_top, s_c, s_0,
                    (hot[0] * W if len(hot) == 1 else np.nan), BET[kc] * W, where, depth))
    return out


if __name__ == '__main__':
    t0 = time.time()
    configs = [(e, g, n, bb) for e, g in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')]
               for n in (6, 10, 20) for bb in (1.0, 3.0, 10.0)]
    jobs = [(88000 + 50 * c + k, 250, *cfg) for c, cfg in enumerate(configs) for k in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    print(f'{time.time()-t0:.0f}s\n')
    hdr = f'{"ensemble":12s} {"graph":6s} {"n":>3s} {"b_b":>4s} {"weak":>5s} | {"Rolle":>5s} {"onlyneg":>7s} | P(s0=sc|1 zero) P(s0=sc) P(stop!=sc) | leftovers: n  min at pos/neg/end  median depth'
    print(hdr)
    pooled = []
    for c, cfg in enumerate(configs):
        A = [r for b in res[12 * c:12 * (c + 1)] for r in b]
        if not A: continue
        rolle = np.array([r[0] for r in A]); nh = np.array([r[1] for r in A])
        posz = np.array([r[2] for r in A]); negz = np.array([r[3] for r in A])
        st, sc, s0 = (np.array([r[k] for r in A]) for k in (4, 5, 6))
        one = nh == 1
        only = rolle & negz & ~posz
        left = [r for r in A if not r[0]]
        wh = [r[9] for r in left]; dp = [r[10] for r in left]
        pooled += A
        print(f'{cfg[0]:12s} {cfg[1]:6s} {cfg[2]:3d} {cfg[3]:4.0f} {len(A):5d} | {rolle.mean():5.3f} {only.mean():7.3f} | '
              f'{np.mean(s0[one] == sc[one]):15.3f} {np.mean(s0 == sc):8.3f} {np.mean(st != sc):11.3f} | '
              f'{len(left):4d}  {wh.count("pos"):3d}/{wh.count("neg"):3d}/{wh.count("end"):3d}  {np.median(dp) if dp else np.nan:.3f}', flush=True)
    A = pooled
    one = np.array([r[1] == 1 for r in A]); zW = np.array([r[7] for r in A])[one]; bcW = np.array([r[8] for r in A])[one]
    print(f'\npooled single-hotter-zero cases: {one.sum()}; zero location beta*·W quantiles '
          f'(5,25,50,75,95%): {np.round(np.percentile(zW, [5,25,50,75,95]), 2)}; fraction < 0: {np.mean(zW < 0):.3f}')
    print(f'   beta*/beta_c quantiles: {np.round(np.percentile(zW / bcW, [5,25,50,75,95]), 2)}')
    neg = zW[zW < 0]; posv = zW[zW > 0]
    print(f'   |beta* W| median: negative side {np.median(-neg):.2f}, positive side {np.median(posv):.2f}; beta_c W median {np.median(bcW):.2f}')
