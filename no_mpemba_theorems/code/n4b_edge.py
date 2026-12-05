"""N4b: exclusion + nearest-neighbour repulsion at the edge. Top state (beta -> -inf) = block packed at the right end.
Edge: the smallest V step sits at the block's left boundary bond (M-K-1 -> M-K) and |eps| = that step / (1 + d),
so the leftmost block particle can detach almost for free at negative T. Theorem side: beta > 0 (repulsion is ferro in
the sorted order). Also the 'attr_out' puzzle: weak at beta < 0, none at beta > 0, energy non-monotone."""
import json, sys, numpy as np
from multiprocessing import Pool
from n4_exclusion import build, mono_sorted
from nc_core import PHI, spectrum, a_of_beta, beta_grid, classify

def one(args):
    ens, k, seed = args
    rng = np.random.default_rng(seed)
    M = int(rng.choice([6, 8, 10])); K = int(rng.integers(2, M // 2 + 1))
    steps = rng.uniform(0.3, 1, M - 1)
    b = M - K - 1                                   # bond index between site M-K-1 and M-K
    d = float(rng.choice([0.0, 0.01, 0.03, 0.1, 0.3]))
    steps[b] = rng.uniform(0.05, 0.25)
    eps = -steps[b] / (1 + d)
    if ens == "edge_wrongplace":                    # same margin but the small step elsewhere
        bb_ = int(rng.choice([i for i in range(M - 1) if i != b]))
        steps[b], steps[bb_] = steps[bb_], steps[b]
    V = np.concatenate([[0], np.cumsum(steps)])
    G = 10 ** rng.uniform(-2, 0, M - 1)
    slow_here = bool(rng.random() < 0.5)
    if slow_here:
        G[b] = 10 ** rng.uniform(-3, -2)
    phi = str(rng.choice(list(PHI))); bbw = float(rng.choice([0.3, 1, 3, 10]))
    _, E0, X = build(M, K, V, eps, G, 1.0, phi); W = E0.max() - E0.min(); bb = bbw / W
    R, E, X = build(M, K, V, eps, G, bb, phi)
    lam, L, Rr, pi = spectrum(R, E, bb); l = L[:, 1] * (mono_sorted(L[:, 1], X) or 1)
    betas = beta_grid(bb, W, nb=6001, bmax_W=300)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb)
    rec = dict(ens=ens, d=d, slow_here=slow_here, l_mono=mono_sorted(L[:, 1], X) != 0, mono_pos=c["mono_pos"],
               weak_pos=bool(c["weak_pos"]), weak_all=bool(c["weak_all"]), z=len(c["zeros"]))
    if c["weak_all"]:
        bc = c["bc_all"]; rec["depth"] = float(np.abs(a[betas < bc]).min() / abs(a[betas == bc][0])); rec["bcW"] = float(bc * W)
    return rec

if __name__ == "__main__":
    jobs = [(e, k, 11_000_000 * (i + 1) + k) for i, e in enumerate(["edge", "edge_wrongplace"]) for k in range(1500)]
    with Pool(12) as p:
        rows = p.map(one, jobs, chunksize=4)
    json.dump(rows, open("results/n4b_edge.json", "w"))
    f = lambda x: f"{np.mean(x)*100:.1f}%" if len(x) else "-"
    for e in ["edge", "edge_wrongplace"]:
        R = [r for r in rows if r["ens"] == e]
        print(f"{e}: n={len(R)} l_mono {f([r['l_mono'] for r in R])} mono_pos {f([r['mono_pos'] for r in R])} weak_pos {f([r['weak_pos'] for r in R])} zeros {sum(r['z']>0 for r in R)} WEAK beta<0 {f([r['weak_all'] for r in R])}")
        for d in [0.0, 0.01, 0.03, 0.1, 0.3]:
            for s in [True, False]:
                Rs = [r for r in R if r["d"] == d and r["slow_here"] == s]
                print(f"   d={d:<5} slow bond at edge={s!s:5}: weak {f([r['weak_all'] for r in Rs])} of {len(Rs)}" + (f", deepest {min([r['depth'] for r in Rs if 'depth' in r], default=1):.3f}"))
