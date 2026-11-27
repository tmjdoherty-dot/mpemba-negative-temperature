"""M5a: what are the ~0.3% failures of the forced rule / parity in M1? Regenerate the same chains
(same seeds and RNG order as m1), flag failures, re-examine each with a much wider beta range and
an exact sign evaluation at the ends."""
import numpy as np, sys
from mpemba_core import generator_from_barriers, slow_modes, energy_resolved, sign_changes, real_zeros, numer_sign_grid


def chains(seed, n, nchain, beta_b, graph):
    rng = np.random.default_rng(seed)
    for _ in range(nchain):
        E = rng.uniform(0, 1, n)
        Bx = rng.uniform(0, 1, (n, n)); Bx = 0.5 * (Bx + Bx.T)
        B = np.maximum.outer(E, E) + Bx
        adj = None
        if graph == 'sparse':
            adj = (rng.uniform(size=(n, n)) < 3.0 / n).astype(float)
            adj = np.triu(adj, 1); adj = adj + adj.T
            perm = rng.permutation(n)
            for a, b in zip(perm, np.roll(perm, 1)):
                adj[a, b] = adj[b, a] = 1.0
        yield E, B, adj


def wide_zeros(l, E, beta_b, bmax):
    u = np.linspace(-1, 1, 400001)
    betas = np.sinh(u * np.arcsinh(bmax / 0.01)) * 0.01
    f = numer_sign_grid(l, E, betas)
    s = np.sign(f); i = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (betas[i] + betas[i + 1])
    j = np.argmin(np.abs(z - beta_b)); z = np.delete(z, j)
    return z


beta_b = 3.0


def batch(args):
    n, g, b = args
    seed = 1000 * n + b + (7 if g == 'sparse' else 0) * 100000
    out, tot = [], 0
    for E, B, adj in chains(seed, n, 1000, beta_b, g):
        R = generator_from_barriers(E, B, beta_b, adj)
        lam, L, pi = slow_modes(R, E, beta_b, k=3)
        if abs(lam[1] - lam[2]) < 1e-10 * abs(lam[1]):
            continue
        tot += 1
        l = L[:, 1]
        Eg, c = energy_resolved(l, E); S = sign_changes(c)
        z = real_zeros(l, E, beta_b)
        neg = np.sum(z < 0)
        forced = int(np.sign(l[np.argmax(E)]) != np.sign(l.sum()))
        ff = (neg % 2) != forced; fp = (len(z) % 2) != ((S - 1) % 2)
        if not (ff or fp):
            continue
        Es = np.sort(E)
        z2 = wide_zeros(l, E, beta_b, 1e7)
        neg2 = np.sum(z2 < 0)
        ok_f = (neg2 % 2) == forced; ok_p = (len(z2) % 2) == ((S - 1) % 2)
        small = np.min(np.abs(c)) / np.max(np.abs(c))
        out.append((n, g, ff, fp, len(z), len(z2), ok_f, ok_p, Es[-1] - Es[-2], Es[1] - Es[0], small,
                    (z2.min() if len(z2) else np.nan), (z2.max() if len(z2) else np.nan)))
    return tot, out


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(n, g, b) for n, g in [(4, 'full'), (20, 'full'), (20, 'sparse')] for b in range(12)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs))
    R = [r for _, o in res for r in o]; T = sum(t for t, _ in res)
    print(f'{T} chains, {len(R)} flagged')
    fixed = sum(1 for r in R if r[6] and r[7])
    print(f'fixed by a wider beta range (|beta| up to 1e7, 400k grid): {fixed}/{len(R)}')
    for r in R[:30]:
        print(f'n={r[0]:2d} {r[1]:6s} forcedfail={r[2]} parityfail={r[3]} zeros {r[4]}->{r[5]} ok_after f={r[6]} p={r[7]} '
              f'top gap {r[8]:.1e} bot gap {r[9]:.1e} min|c|/max {r[10]:.1e} zero range [{r[11]:.3g}, {r[12]:.3g}]')
    left = [r for r in R if not (r[6] and r[7])]
    print(f'still failing after wide range: {len(left)}')
    for r in left:
        print(r)
