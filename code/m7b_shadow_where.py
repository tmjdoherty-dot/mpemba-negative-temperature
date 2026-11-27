"""M7b: for weak direct extrema explained by Rolle, is the hotter real zero at negative T or positive T?"""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes
from m5b_ensembles import draw
from m7_shadow import analyse, BB


def batch(args):
    seed, nchain, ens, graph = args
    rng = np.random.default_rng(seed); out = []
    for _ in range(nchain):
        E, R = draw(rng, 10, ens, BB, graph)
        lam, L, pi = slow_modes(R, E, BB, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]): continue
        z, ext = analyse(L[:, 1], E)
        if len(ext):
            bw = ext.min(); hot = z[z < bw]
            out.append((len(hot) > 0, np.any((hot > 0)), np.any(hot < 0), np.any((hot < 0) & (hot >= -BB))))
    return out


if __name__ == '__main__':
    t0 = time.time()
    for ens, graph in [('arr_unif', 'sparse'), ('glauber_exp', 'path'), ('metro', 'grid'), ('gauss_logn', 'full')]:
        with ProcessPoolExecutor(12) as ex:
            A = np.array([r for b in ex.map(batch, [(9000 + k, 500, ens, graph) for k in range(24)]) for r in b])
        rolle, posz, negz, negw = A.T
        only_neg = rolle & negz & ~posz
        print(f'{ens:12s}/{graph:6s}: {len(A)} weak extrema | Rolle {rolle.mean():.3f} | hotter zero at positive T {posz.mean():.3f}, '
              f'at negative T {negz.mean():.3f} (|T|>=T_b: {negw.mean():.3f}) | ONLY at negative T (hidden shadow) {only_neg.mean():.3f}', flush=True)
    print(f'{time.time()-t0:.0f}s')
