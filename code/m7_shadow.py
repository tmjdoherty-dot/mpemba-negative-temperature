"""M7: is every weak direct Mpemba extremum a 'shadow' of a nearby zero of a2?
For random chains: find extrema of a2 in (0, beta_b). Class R: a real zero exists hotter than the
extremum (beta < beta_w, incl. negative T) -> Rolle. Class C: no such real zero -> distance from beta_w
to the nearest complex zero. Control: chains WITHOUT a weak extremum, same beta_w (resampled from the
class-C list), distance to their nearest complex zero."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes
from m5b_ensembles import draw
from m4_complex_zeros import zeros_in_box

BB = 3.0
BET = np.concatenate([-np.logspace(3, -3, 3000), np.logspace(-3, np.log10(0.999 * BB), 3000)])


def analyse(l, E):
    X = -np.outer(BET, E); X -= X.max(axis=1, keepdims=True); P = np.exp(X)
    num = P @ l; a = num / P.sum(axis=1)
    s = np.sign(num); i = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (BET[i] + BET[i + 1]); z = z[np.abs(z - BB) > 0.02 * BB]
    pos = (BET > 1e-3) & (BET < 0.98 * BB)
    da = np.diff(a); j = np.where((np.sign(da[1:]) != np.sign(da[:-1])))[0] + 1
    ext = BET[j][pos[j]]
    return z, ext


def batch(args):
    seed, nchain, ens, graph = args
    rng = np.random.default_rng(seed); out = []
    for _ in range(nchain):
        E, R = draw(rng, 10, ens, BB, graph)
        lam, L, pi = slow_modes(R, E, BB, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        l = L[:, 1]
        z, ext = analyse(l, E)
        zc = zeros_in_box(l, np.zeros(len(l)), E, (-3 * BB, 2 * BB), (-0.05, 3.0), nre=600, nim=300)
        zc = zc[zc.imag > 1e-6]
        out.append((z, ext, zc))
    return out


def nearest(zc, b):
    return np.min(np.abs(zc - b)) if len(zc) else np.inf


if __name__ == '__main__':
    t0 = time.time()
    for ens, graph in [('arr_unif', 'sparse'), ('glauber_exp', 'path')]:
        with ProcessPoolExecutor(12) as ex:
            res = [r for b in ex.map(batch, [(5000 + k, 300, ens, graph) for k in range(36)]) for r in b]
        weak = [(z, e, zc) for z, e, zc in res if len(e)]
        none = [(z, e, zc) for z, e, zc in res if not len(e)]
        clsR = clsC = 0; dC = []; bw = []
        for z, e, zc in weak:
            bwk = e.min()                                   # hottest positive extremum
            if np.any(z < bwk):
                clsR += 1
            else:
                clsC += 1; dC.append(nearest(zc, bwk)); bw.append(bwk)
        rng = np.random.default_rng(1)
        ctrl = [nearest(none[k][2], bw[rng.integers(len(bw))]) for k in rng.integers(len(none), size=min(4000, len(none)))] if bw else []
        dC, ctrl = np.array(dC), np.array(ctrl)
        print(f'{ens}/{graph}: {len(res)} chains, {len(weak)} with a weak direct extremum: Rolle (hotter real zero) {clsR} '
              f'({clsR/max(1,len(weak)):.2f}), no real zero {clsC}', flush=True)
        if len(dC):
            print(f'   nearest complex zero to the extremum: median {np.median(dC):.3f} [IQR {np.percentile(dC,25):.3f}-{np.percentile(dC,75):.3f}]  '
                  f'control (no-extremum chains, same beta): median {np.median(ctrl):.3f} [IQR {np.percentile(ctrl,25):.3f}-{np.percentile(ctrl,75):.3f}]  '
                  f'ratio {np.median(dC)/np.median(ctrl):.2f}; frac with a complex zero within |d|<0.5: {np.mean(dC<0.5):.2f} vs {np.mean(ctrl<0.5):.2f}', flush=True)
    print(f'{time.time()-t0:.0f}s')
