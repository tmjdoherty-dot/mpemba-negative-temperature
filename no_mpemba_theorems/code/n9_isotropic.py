"""N9: experimental robustness of the Langevin edge model. One spherical colloid: isotropic mobility D_x = D_y.
Slowness of x must then come from the potential (soft x at the edge, stiff y: k2 = 2g(1+d2), d2 large).
Also distance from the edge d1 (k1 = g(1+d1)). Reports weak flag, dip depth, turn location, gap ratio."""
import json, itertools, numpy as np
from multiprocessing import Pool
from nc_core import spectrum, a_of_beta, beta_grid, classify
from n2_langevin2d import grid_generator, monotone_2d

def one(p):
    d1, d2, Dr, bbw, n = p
    r = (np.arange(n) + .5) / n; yt = r[-1]; X, Y = np.meshgrid(r, r, indexing="ij")
    V = (1 + d1) * X**2 + 2 * (1 + d2) * Y**2 - X**2 * (1 - (1 - Y**2 / yt**2) ** 2)
    W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, Dr, 1.0, 1 / n, bb); E = V.ravel()
    lam, L, Rr, pi = spectrum(Rg, E, bb); mono = monotone_2d(L[:, 1], V.shape); l = L[:, 1] * (mono or 1)
    betas = beta_grid(bb, W, nb=8001, bmax_W=3000)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-3)
    out = dict(d1=d1, d2=d2, Dr=Dr, bbW=bbw, n=n, l_mono=mono != 0, mono_pos=c["mono_pos"], z=len(c["zeros"]),
               weak=bool(c["weak_all"]), gap=float(lam[1] / lam[2]))
    # x-share of the slow mode: variance of l explained by x alone (pi-weighted)
    Lm = l.reshape(V.shape); P = pi.reshape(V.shape)
    fx = (Lm * P).sum(1) / P.sum(1); out["x_share"] = float(((fx[:, None] - (l * pi).sum()) ** 2 * P).sum() / ((l - (l * pi).sum()) ** 2 * pi).sum())
    if c["weak_all"]:
        bc = c["bc_all"]; ac = abs(a[betas == bc][0]); out["depth"] = float(np.abs(a[betas < bc]).min() / ac); out["bcW"] = float(bc * W)
    return out

if __name__ == "__main__":
    grid = list(itertools.product([0.0, 0.01, 0.03, 0.1, 0.3], [0.0, 1.0, 3.0, 10.0, 30.0], [1.0, 1e-2], [0.3, 1.0, 3.0], [40]))
    with Pool(12) as p:
        rows = p.map(one, grid, chunksize=1)
    json.dump(rows, open("results/n9_isotropic.json", "w"))
    print("T>0 monotone all:", all(r["mono_pos"] for r in rows), " l monotone all:", all(r["l_mono"] for r in rows), " zeros:", sum(r["z"] for r in rows))
    for Dr in [1.0, 1e-2]:
        print(f"\nD_x/D_y = {Dr:g}: rows d1, cols d2 -> 'weak count/3 baths, best dip %' ; slow-mode x-share (median)")
        print("d1 \ d2 | " + " | ".join(f"{d2:g}" for d2 in [0, 1, 3, 10, 30]))
        for d1 in [0.0, 0.01, 0.03, 0.1, 0.3]:
            cells = []
            for d2 in [0, 1, 3, 10, 30]:
                R = [r for r in rows if r["Dr"] == Dr and r["d1"] == d1 and r["d2"] == d2]
                w = [r for r in R if r["weak"]]
                best = (1 - min(r["depth"] for r in w)) * 100 if w else 0
                cells.append(f"{len(w)}/3, {best:.0f}% (x {np.median([r['x_share'] for r in R]):.2f})")
            print(f"{d1:<6g} | " + " | ".join(cells))
