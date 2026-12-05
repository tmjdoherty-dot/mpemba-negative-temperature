"""N5: design a deeper negative-T dip in the 2D cooperative single well using the screening mechanism.
V = k1 x^2 + k2 y^2 - g x^2 y^(2m) on the quarter box, k1 = g(1+d1), k2 = m g (1+d2) (keeps dV/dy >= 0), g >= 0.
Sharper switch (large m) + stiff y + slow x should mimic the binary fast spin."""
import json, sys, itertools, numpy as np
from multiprocessing import Pool
from n2_langevin2d import grid_generator, monotone_2d
from nc_core import spectrum, a_of_beta, beta_grid, classify

def one(p):
    m, d1, d2, Dr, bbw, n, g = p
    r = (np.arange(n) + .5) / n; X, Y = np.meshgrid(r, r, indexing="ij")
    k1 = g * (1 + d1); k2 = m * g * (1 + d2)
    V = k1 * X**2 + k2 * Y**2 - g * X**2 * Y**(2 * m)
    assert np.diff(V, axis=0).min() > -1e-12 and np.diff(V, axis=1).min() > -1e-12
    W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, Dr, 1.0, 1 / n, bb); E = V.ravel()
    lam, L, Rr, pi = spectrum(Rg, E, bb)
    mono = monotone_2d(L[:, 1], V.shape); l = L[:, 1] * (mono or 1)
    betas = beta_grid(bb, W, nb=8001, bmax_W=500)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-4)
    out = dict(m=m, d1=d1, d2=d2, Dr=Dr, bbW=bbw, n=n, g=g, l_mono=mono != 0, mono_pos=c["mono_pos"], weak=bool(c["weak_all"]), z=len(c["zeros"]))
    if c["weak_all"]:
        bc = c["bc_all"]; out["depth"] = float(np.abs(a[betas < bc]).min() / abs(a[betas == bc][0])); out["bcW"] = float(bc * W)
    return out

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    grid = list(itertools.product([1, 2, 4, 8], [0.0, 0.01], [0.0, 0.3, 1.0, 3.0], [1e-1, 1e-2, 1e-3], [0.3, 1, 3, 10], [n], [1.0, 3.0]))
    with Pool(12) as pool:
        rows = pool.map(one, grid, chunksize=1)
    json.dump(rows, open(f"results/n5_design_n{n}.json", "w"))
    print("all l monotone:", all(r["l_mono"] for r in rows), " all mono at beta>0:", all(r["mono_pos"] for r in rows), " zeros:", sum(r["z"] for r in rows))
    for m in [1, 2, 4, 8]:
        R = [r for r in rows if r["m"] == m]; Wk = [r for r in R if r["weak"]]
        print(f"m={m}: weak {len(Wk)}/{len(R)}; deepest dip {min([r['depth'] for r in Wk], default=1):.3f}; median depth {np.median([r['depth'] for r in Wk]) if Wk else 1:.3f}")
    best = sorted([r for r in rows if r["weak"]], key=lambda r: r["depth"])[:8]
    for r in best: print("  ", {k: r[k] for k in ["m", "d1", "d2", "Dr", "bbW", "g", "depth", "bcW"]})
