"""N11: dip vs mobility ratio r = D_x/D_y in the Langevin edge model. Fine r grid x (d1, d2, beta_b W).
Also the slow mode's bending at the top: B = max_x |l(x, y_top) - l(x, y_0)| / range(l)."""
import json, itertools, numpy as np
from multiprocessing import Pool
from nc_core import a_of_beta, beta_grid, classify, slow_left_sparse
from n2_langevin2d import grid_generator, monotone_2d
from n9c_cold import model

def one(p):
    d1, d2, r, bbw, n = p
    V = model(d1, d2, n); W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, r, 1.0, 1 / n, bb); E = V.ravel()
    lam, Lv = slow_left_sparse(Rg)
    l = Lv[:, 1]; l = l * (monotone_2d(l, V.shape) or 1)
    Lm = l.reshape(V.shape)
    B = float(np.abs(Lm[:, -1] - Lm[:, 0]).max() / np.ptp(l))
    betas = beta_grid(bb, W, nb=8001, bmax_W=3000)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-4)
    dip = 0.0
    if c["weak_all"]:
        bc = c["bc_all"]; dip = 1 - float(np.abs(a[betas < bc]).min() / abs(a[betas == bc][0]))
    return dict(d1=d1, d2=d2, r=r, bbW=bbw, n=n, dip=dip, B=B, mono_pos=c["mono_pos"], z=len(c["zeros"]), lam2=float(lam[1]), lam3=float(lam[2]))

if __name__ == "__main__":
    R = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05]
    grid = list(itertools.product([0.0, 0.01], [1.0, 3.0], R, [0.3, 1.0, 3.0], [60]))
    with Pool(8) as p:
        rows = p.map(one, grid)
    json.dump(rows, open("results/n11_dip_law.json", "w"))
    print("T>0 monotone all:", all(x["mono_pos"] for x in rows), " zeros:", sum(x["z"] for x in rows))
    for d1 in [0.0, 0.01]:
        for d2 in [1.0, 3.0]:
            for bbw in [0.3, 1.0, 3.0]:
                S = sorted([x for x in rows if x["d1"] == d1 and x["d2"] == d2 and x["bbW"] == bbw], key=lambda x: x["r"])
                d0 = S[0]["dip"]
                # linear fit of dip vs r over r in [0.1, 0.9] -> intercept and zero crossing r*
                F = [x for x in S if 0.1 <= x["r"] <= 0.9 and x["dip"] > 0]
                if len(F) >= 3:
                    k, b0 = np.polyfit([x["r"] for x in F], [x["dip"] for x in F], 1); rstar = -b0 / k
                    rms = np.sqrt(np.mean([(x["dip"] - (k * x["r"] + b0)) ** 2 for x in F]))
                else:
                    b0 = rstar = rms = float("nan")
                print(f"d1={d1} d2={d2} bbW={bbw}: dip(r->0) {d0*100:5.1f}% | linear fit [0.1,0.9]: dip0 {b0*100:5.1f}%, r* {rstar:.3f}, rms {rms*100:.2f} pts | "
                      + " ".join(f"{x['r']}:{x['dip']*100:.0f}" for x in S))
                print("        top bending B(r): " + " ".join(f"{x['r']}:{x['B']:.3f}" for x in S))
