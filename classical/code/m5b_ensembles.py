"""M5b: is 'negative-T strong Mpemba is more common than direct' an ensemble artifact?
Ensembles x graphs x bath beta. Fair window: neg zeros with |T*| >= T_b (beta* in [-beta_b, 0))
vs direct zeros (beta in (0, beta_b)): mirror images. Also degenerate top levels (integer energies):
level-sum rule vs single-state rule."""
import numpy as np, time, sys
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import slow_modes, energy_resolved

U = np.linspace(-1, 1, 20001)
BETAS = np.sinh(U * np.arcsinh(1e5 / 0.01)) * 0.01


def adjacency(rng, n, graph):
    if graph == 'full':
        A = np.ones((n, n))
    elif graph == 'sparse':
        A = (rng.uniform(size=(n, n)) < 3.0 / n).astype(float); A = np.triu(A, 1); A = A + A.T
        p = rng.permutation(n)
        for a, b in zip(p, np.roll(p, 1)): A[a, b] = A[b, a] = 1
    elif graph == 'path':
        A = np.zeros((n, n)); i = np.arange(n - 1); A[i, i + 1] = A[i + 1, i] = 1
    elif graph == 'grid':
        r, c = 2, n // 2; A = np.zeros((n, n))
        for k in range(n):
            a, b = divmod(k, c)
            if b + 1 < c: A[k, k + 1] = A[k + 1, k] = 1
            if a + 1 < r: A[k, k + c] = A[k + c, k] = 1
    np.fill_diagonal(A, 0)
    return A


def draw(rng, n, ens, beta_b, graph):
    A = adjacency(rng, n, graph)
    if ens == 'arr_unif':          # M1 baseline: uniform E, Arrhenius with uniform barrier excess
        E = rng.uniform(0, 1, n); X = rng.uniform(0, 1, (n, n))
        X = 0.5 * (X + X.T); K = np.exp(-beta_b * (np.maximum.outer(E, E) + X - E[:, None]))
    elif ens == 'metro':           # Metropolis, uniform E, no barriers
        E = rng.uniform(0, 1, n); K = np.minimum(1.0, np.exp(-beta_b * (E[None, :] - E[:, None])))
    elif ens == 'gauss_logn':      # Gaussian E, Arrhenius with log-normal barrier excess
        E = rng.normal(0, 0.3, n); X = np.exp(rng.normal(-1, 1, (n, n)))
        X = 0.5 * (X + X.T); K = np.exp(-beta_b * (np.maximum.outer(E, E) + X - E[:, None]))
    elif ens == 'glauber_exp':     # exponential E, Glauber rates with random symmetric prefactors
        E = rng.exponential(0.3, n); P = rng.exponential(1, (n, n)); P = 0.5 * (P + P.T)
        K = P / (1 + np.exp(beta_b * (E[None, :] - E[:, None])))
    elif ens == 'int_metro':       # integer energies 0..3: degenerate levels everywhere
        E = rng.integers(0, 4, n).astype(float) / 3.0
        K = np.minimum(1.0, np.exp(-beta_b * (E[None, :] - E[:, None])))
    K = K * A; np.fill_diagonal(K, 0)
    R = K.T.copy(); R[np.diag_indices(n)] = -K.sum(axis=1)
    return E, R


def zeros(l, E, beta_b):
    X = -np.outer(BETAS, E); X -= X.max(axis=1, keepdims=True)
    f = np.exp(X) @ l
    s = np.sign(f); i = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (BETAS[i] + BETAS[i + 1])
    if len(z):
        j = np.argmin(np.abs(z - beta_b))
        if abs(z[j] - beta_b) < 0.02 * beta_b: z = np.delete(z, j)
    return z


def batch(args):
    seed, n, ens, beta_b, graph, nchain = args
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(nchain):
        E, R = draw(rng, n, ens, beta_b, graph)
        lam, L, pi = slow_modes(R, E, beta_b, k=3)
        if abs(lam[1] - lam[2]) < 1e-8 * abs(lam[1]) or abs(lam[1]) < 1e-14:
            continue
        l = L[:, 1]
        z = zeros(l, E, beta_b)
        Eg, c = energy_resolved(l, E)
        tot = np.sign(l.sum())
        lvl_rule = int(np.sign(c[-1]) != tot)                 # level-sum rule
        top_states = np.where(np.abs(E - E.max()) < 1e-9)[0]
        st_rule = int(np.sign(l[top_states[0]]) != tot)       # single arbitrary top state
        neg = z[z < 0]; dirp = z[(z > 0) & (z < beta_b)]; inv = z[z > beta_b]
        rows.append((len(neg), np.sum(neg >= -beta_b), len(dirp), len(inv), lvl_rule, st_rule,
                     int(len(top_states) > 1)))
    return rows


def main():
    n = 10; nchain = 500; nb = 12
    ens_list = ['arr_unif', 'metro', 'gauss_logn', 'glauber_exp', 'int_metro']
    graphs = ['full', 'sparse', 'path', 'grid']
    bbs = [1.0, 3.0, 10.0]
    t0 = time.time(); batch((1, n, 'arr_unif', 3.0, 'full', 50)); print(f'bench 50 chains {time.time()-t0:.2f}s', flush=True)
    jobs, keys = [], []
    for e in ens_list:
        for g in graphs:
            for bb in bbs:
                keys.append((e, g, bb))
                jobs += [(100003 * len(keys) + k, n, e, bb, g, nchain) for k in range(nb)]
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(batch, jobs, chunksize=2))
    print(f'{len(jobs)} batches in {time.time()-t0:.0f}s\n')
    print(f'{"ensemble":12s} {"graph":6s} {"b_b":>4s} {"N":>5s} | {"P(neg)":>6s} {"P(neg,|T|>=Tb)":>14s} {"P(dir)":>6s} {"P(inv)":>6s} {"hidden":>6s} | lvl-rule st-rule degen-top')
    allrows = {}
    for k, key in enumerate(keys):
        rows = np.array([r for b in res[k * nb:(k + 1) * nb] for r in b])
        allrows[key] = rows
        neg, negw, dirp, inv, lv, st, dg = rows.T
        hidden = (negw > 0) & (dirp == 0) & (inv == 0)
        print(f'{key[0]:12s} {key[1]:6s} {key[2]:4.0f} {len(rows):5d} | {np.mean(neg>0):6.3f} {np.mean(negw>0):14.3f} {np.mean(dirp>0):6.3f} {np.mean(inv>0):6.3f} {np.mean(hidden):6.3f} | '
              f'{np.mean((neg%2)==lv):.4f}  {np.mean((neg%2)==st):.4f}  {np.mean(dg):.2f}', flush=True)
    np.save('results/m5b_rows.npy', np.array([(*k, *r) for k, v in allrows.items() for r in v], dtype=object), allow_pickle=True)


if __name__ == '__main__':
    main()
