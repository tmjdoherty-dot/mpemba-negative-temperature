"""N13: weird #54 through the edge-Rolle lens. For the n4b edge-designed repulsive exclusion instances, compute
end ratio |a2(T=-0)| / |a2(T=inf)| (top-level average of l2 vs uniform average). Prediction: >> 1 (l2 collective),
unlike ~1 for an edge spin. Also: how much of l2's range is carried by the edge particle's detachment?"""
import json, numpy as np
from multiprocessing import Pool
from n4_exclusion import build, mono_sorted
from nc_core import PHI, spectrum

def one(args):
    ens, k, seed = args
    rng = np.random.default_rng(seed)                 # identical draws to n4b_edge.one
    M = int(rng.choice([6, 8, 10])); K = int(rng.integers(2, M // 2 + 1))
    steps = rng.uniform(0.3, 1, M - 1); b = M - K - 1
    d = float(rng.choice([0.0, 0.01, 0.03, 0.1, 0.3])); steps[b] = rng.uniform(0.05, 0.25); eps = -steps[b] / (1 + d)
    V = np.concatenate([[0], np.cumsum(steps)]); G = 10 ** rng.uniform(-2, 0, M - 1)
    slow_here = bool(rng.random() < 0.5)
    if slow_here: G[b] = 10 ** rng.uniform(-3, -2)
    phi = str(rng.choice(list(PHI))); bbw = float(rng.choice([0.3, 1, 3, 10]))
    _, E0, X = build(M, K, V, eps, G, 1.0, phi); W = E0.max() - E0.min(); bb = bbw / W
    R, E, X = build(M, K, V, eps, G, bb, phi)
    lam, L, Rr, pi = spectrum(R, E, bb); l = L[:, 1]
    top = E > E.max() - 1e-9 * W
    end = abs(l[top].mean()) / abs(l.mean())
    # spread of l within the top level relative to l's range
    within = np.ptp(l[top]) / np.ptp(l)
    # where is the top level within l's range? 0 = at the extreme of l, 1 = at the uniform mean
    lt = l[top].mean(); ext = l[np.argmax(np.abs(l - l.mean()))]
    pos = abs(lt - ext) / abs(l.mean() - ext)
    return dict(d=d, slow_here=slow_here, ntop=int(top.sum()), end=float(end), within=float(within), pos=float(pos))

if __name__ == "__main__":
    jobs = [("edge", k, 11_000_000 + k) for k in range(1500)]
    with Pool(8) as p:
        rows = p.map(one, jobs)
    json.dump(rows, open("results/n13_exclusion_ends.json", "w"))
    q = lambda v: np.quantile(v, [0, .1, .5, .9, 1]).round(3)
    for d in [0.0, 0.01, 0.1, 0.3]:
        for s in [True, False]:
            R = [r for r in rows if r["d"] == d and r["slow_here"] == s]
            print(f"d={d:<5} slow edge bond={s!s:5} n={len(R):4d} top-level size {q([r['ntop'] for r in R])[2]:.0f}: "
                  f"|a2(-0)|/|a2(inf)| quantiles {q([r['end'] for r in R])}; top avg position (0 = extreme of l2, 1 = uniform mean) median {np.median([r['pos'] for r in R]):.3f}")
