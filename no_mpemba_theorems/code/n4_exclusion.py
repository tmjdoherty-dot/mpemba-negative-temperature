"""N4: Ohga's second example. K hard-core particles on M sites, monotone (increasing) potential V, nearest-neighbour
hops with rate G_bond * phi(beta_b dE). Optional nearest-neighbour energy coupling: E = sum V(x_i) - eps * #adjacent pairs.
Order: sorted position vectors, componentwise. Prediction: eps = 0 forbidden at every real beta (FKG at all beta);
eps != 0 may open the weak effect at beta < 0."""
import json, sys, time, itertools
import numpy as np
from nc_core import PHI, spectrum, a_of_beta, beta_grid, classify


def build(M, K, V, eps, G, beta_b, phi):
    confs = list(itertools.combinations(range(M), K))
    index = {c: i for i, c in enumerate(confs)}
    X = np.array(confs)
    occ = np.zeros((len(confs), M), bool)
    occ[np.arange(len(confs))[:, None], X] = True
    E = V[X].sum(1) - eps * (occ[:, 1:] & occ[:, :-1]).sum(1)
    n = len(confs)
    R = np.zeros((n, n))
    f = PHI[phi]
    for i, c in enumerate(confs):
        s = set(c)
        for p in c:
            for q in (p - 1, p + 1):
                if 0 <= q < M and q not in s:
                    d = tuple(sorted((s - {p}) | {q}))
                    j = index[d]
                    R[j, i] += G[min(p, q)] * f(beta_b * (E[j] - E[i]))
    R[np.arange(n), np.arange(n)] = -R.sum(0)
    return R, E, X


def mono_sorted(l, X, tol=1e-9):
    """monotone in componentwise order of sorted positions: compare all pairs differing by one particle moving by one."""
    index = {tuple(x): i for i, x in enumerate(X)}
    d = []
    for i, x in enumerate(X):
        for k in range(len(x)):
            y = list(x); y[k] += 1
            j = index.get(tuple(y))
            if j is not None:
                d.append(l[j] - l[i])
    d = np.array(d); sc = tol * np.abs(l).max()
    return 1 if np.all(d >= -sc) else (-1 if np.all(d <= sc) else 0)


def run_one(args):
    ens, k, seed = args
    rng = np.random.default_rng(seed)
    M = int(rng.choice([6, 8, 10, 12])); K = int(rng.integers(2, M // 2 + 1))
    steps = rng.uniform(0.05, 1, M - 1) ** 2 + 0.02
    V = np.concatenate([[0], np.cumsum(steps)])
    smin = steps.min()
    if ens == "pure":
        eps = 0.0
    elif ens == "attr_in":        # attraction, energy still monotone in the order
        eps = smin * rng.uniform(0.3, 1.0)
    elif ens == "attr_out":       # attraction beyond the monotone-energy condition
        eps = smin * rng.uniform(1.5, 5.0)
    elif ens == "rep_in":         # repulsion, energy still monotone
        eps = -smin * rng.uniform(0.3, 1.0)
    G = 10 ** rng.uniform(-2, 0, M - 1)
    phi = str(rng.choice(list(PHI)))
    bbw = float(rng.choice([0.3, 1, 3, 10]))
    R0, E0, X = build(M, K, V, eps, G, 1.0, phi)
    W = E0.max() - E0.min(); bb = bbw / W
    R, E, X = build(M, K, V, eps, G, bb, phi)
    lam, L, Rr, pi = spectrum(R, E, bb)
    l = L[:, 1].copy()
    mono = mono_sorted(l, X)
    if mono == -1:
        l = -l
    betas = beta_grid(bb, W, nb=6001, bmax_W=300)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb)
    hot = betas < bb * (1 - 1e-6)
    rec = dict(ens=ens, k=k, M=M, K=K, eps_over_smin=float(eps / smin), phi=phi, bbW=bbw, l_mono=int(mono != 0),
               degen=bool(abs(lam[1] - lam[2]) < 1e-9 * abs(lam[1])),
               mono_pos=c["mono_pos"], weak_pos=bool(c["weak_pos"]), weak_all=bool(c["weak_all"]),
               z_pos=len(c["zeros_pos"]), z_neg=len(c["zeros_neg"]), z_cold=len(c["zeros_cold"]),
               hot_sign_fixed=bool(np.all(a[hot] < 0) or np.all(a[hot] > 0)))
    if c["weak_all"]:
        bc = c["bc_all"]; ac = abs(a[betas == bc][0])
        rec.update(bcW=float(bc * W), depth=float(np.abs(a[betas < bc]).min() / ac))
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    out = sys.argv[2] if len(sys.argv) > 2 else "results/n4_rows.json"
    counts = {"pure": 1500, "attr_in": 1500, "attr_out": 800, "rep_in": 800}
    jobs = [(ens, k, 9_000_000 * (e + 1) + k) for e, (ens, m) in enumerate(counts.items()) for k in range(max(1, int(m * scale)))]
    t0 = time.time()
    with Pool(12) as p:
        rows = p.map(run_one, jobs, chunksize=2)
    json.dump(rows, open(out, "w"))
    print(f"{len(rows)} rows, {time.time() - t0:.0f} s")
    f = lambda x: f"{np.mean(x)*100:.1f}%"
    for e in counts:
        Rw = [r for r in rows if r["ens"] == e]
        print(f"{e:9s} n={len(Rw)} l_mono {f([r['l_mono'] for r in Rw])} mono_pos {f([r['mono_pos'] for r in Rw])} weak_pos {f([r['weak_pos'] for r in Rw])} "
              f"zeros pos/neg/cold {sum(r['z_pos']>0 for r in Rw)}/{sum(r['z_neg']>0 for r in Rw)}/{sum(r['z_cold']>0 for r in Rw)} "
              f"hot sign fixed {f([r['hot_sign_fixed'] for r in Rw])} WEAK beta<0 {f([r['weak_all'] for r in Rw])} degen {sum(r['degen'] for r in Rw)}")
