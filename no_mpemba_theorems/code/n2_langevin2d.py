"""N2: overdamped Langevin in a 2D single well symmetric under x -> -x and y -> -y, in a square box [-1,1]^2.
Gibbs starts are even-even, so the relevant sector is the quarter box [0,1]^2 with reflecting edges (Liu et al.'s
half-problem trick in 2D). V = k1 r1^2 + k2 r2^2 + c1 r1^4 + c2 r2^4 - g r1^2 r2^2, r_i = |x_i|.
Class C+ (g >= 0, dV/dr_i >= 0 on the box): FKG at beta > 0 forbids a nonmonotone a2 and every strong zero.
Controls: g = 0 (separable, product measure: forbidden at both signs); 1D symmetric single well (Liu class).
Also g < 0 (no theorem on either side) for comparison. Discretisation: finite-volume grid, nearest-neighbour
rates D_i/h^2 exp(-beta_b dV/2) (detailed balance; monotone chain when g >= 0)."""
import json, sys, time
import numpy as np
from nc_core import spectrum, a_of_beta, beta_grid, classify


def grid_generator(V, D1, D2, h, beta_b):
    n1, n2 = V.shape
    idx = np.arange(n1 * n2).reshape(n1, n2)
    Vf = V.ravel()
    n = n1 * n2
    R = np.zeros((n, n))
    for (sl_a, sl_b, D) in [((slice(0, -1), slice(None)), (slice(1, None), slice(None)), D1),
                            ((slice(None), slice(0, -1)), (slice(None), slice(1, None)), D2)]:
        a, b = idx[sl_a].ravel(), idx[sl_b].ravel()
        dV = Vf[b] - Vf[a]
        R[b, a] += D / h ** 2 * np.exp(-0.5 * beta_b * dV)
        R[a, b] += D / h ** 2 * np.exp(0.5 * beta_b * dV)
    R[np.arange(n), np.arange(n)] = -R.sum(axis=0)
    return R


def monotone_2d(l, shape, tol=1e-9):
    L = l.reshape(shape)
    d = np.concatenate([np.diff(L, axis=0).ravel(), np.diff(L, axis=1).ravel()])
    sc = tol * np.abs(l).max()
    return 1 if np.all(d >= -sc) else (-1 if np.all(d <= sc) else 0)


def run_one(args):
    ens, k, seed, ngrid = args
    rng = np.random.default_rng(seed)
    r = (np.arange(ngrid) + 0.5) / ngrid
    h = 1.0 / ngrid
    R1, R2 = np.meshgrid(r, r, indexing="ij")
    rec = dict(ens=ens, k=k, ngrid=ngrid)
    if ens == "liu1d":                      # 1D symmetric single well on the half line (total order)
        k1 = rng.uniform(0.1, 3); c1 = rng.uniform(-0.4, 1) * k1 / 2   # keep V' >= 0 on [0,1]
        c1 = max(c1, -k1 / 2 * 0.99)
        V = (k1 * r ** 2 + c1 * r ** 4)[:, None]
        D1 = 1.0; D2 = 0.0
        bbw = float(rng.choice([0.3, 1, 3, 10, 30]))
        W = V.max() - V.min(); bb = bbw / W
        Rg = grid_generator(V, D1, 1.0, h, bb)
        rec.update(params=[k1, c1], bbW=bbw)
        shape = V.shape
    else:
        g = rng.uniform(0.5, 3.0)
        if ens == "sep":
            g_eff = 0.0
        elif ens == "neg":
            g_eff = -g
        else:
            g_eff = g
        # margins: k_i = g (1 + d_i) - 2 c_i keeps dV/dr_i >= 0 at r_j = 1 (for c_i >= 0 margin is in k_i + 2c_i - g)
        d1 = rng.uniform(0, 0.4) ** 2 if ens != "C+wide" else rng.uniform(0, 2)
        d2 = rng.uniform(0, 2)
        c1, c2 = rng.uniform(0, 1, 2) * g * rng.choice([0, 1], 2)
        k1 = g * (1 + d1) if ens != "neg" else g * d1
        k2 = g * (1 + d2) if ens != "neg" else g * d2
        V = k1 * R1 ** 2 + k2 * R2 ** 2 + c1 * R1 ** 4 + c2 * R2 ** 4 - g_eff * R1 ** 2 * R2 ** 2
        if ens in ("C+", "C+wide", "sep"):
            dV1 = np.diff(V, axis=0); dV2 = np.diff(V, axis=1)
            assert dV1.min() > -1e-12 and dV2.min() > -1e-12, "V not monotone"
        Dr = 10 ** rng.uniform(-3, 0)
        D1, D2 = (Dr, 1.0) if rng.random() < 0.5 else (1.0, Dr)
        bbw = float(rng.choice([0.3, 1, 3, 10, 30]))
        W = V.max() - V.min(); bb = bbw / W
        Rg = grid_generator(V, D1, D2, h, bb)
        rec.update(params=[k1, k2, c1, c2, g_eff, D1, D2], d1=d1, d2=d2, bbW=bbw, slow=1 if D1 < D2 else 2)
        shape = V.shape
    E = V.ravel()
    lam, L, Rr, pi = spectrum(Rg, E, bb)
    l = L[:, 1].copy()
    mono = monotone_2d(l, shape)
    if mono == -1:
        l = -l
    rec["l_mono"] = int(mono != 0)
    rec["gap_ratio"] = float(lam[2] / lam[1])
    betas = beta_grid(bb, W, nb=6001, bmax_W=300)
    a = a_of_beta(l, E, betas)
    c = classify(a, betas, bb)
    hot = betas < bb * (1 - 1e-6)
    rec.update(mono_pos=c["mono_pos"], weak_pos=bool(c["weak_pos"]), weak_all=bool(c["weak_all"]),
               z_pos=len(c["zeros_pos"]), z_neg=len(c["zeros_neg"]), z_cold=len(c["zeros_cold"]),
               hot_sign_fixed=bool(np.all(a[hot] < 0) or np.all(a[hot] > 0)))
    if c["weak_all"]:
        bc = c["bc_all"]; ac = abs(a[betas == bc][0])
        rec.update(bcW=float(bc * W), depth=float(np.abs(a[betas < bc]).min() / ac))
    if c["weak_pos"]:
        rec["TcW_pos"] = float(1 / (c["Tc_pos"] * W))
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    ngrid = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    out = sys.argv[3] if len(sys.argv) > 3 else f"results/n2_rows_n{ngrid}.json"
    counts = {"C+": 1500, "C+wide": 500, "sep": 500, "neg": 800, "liu1d": 500}
    jobs = []
    for e, (ens, m) in enumerate(counts.items()):
        for k in range(max(1, int(m * scale))):
            jobs.append((ens, k, 7_000_000 * (e + 1) + k, ngrid if ens != "liu1d" else 200))
    t0 = time.time()
    with Pool(12) as p:
        rows = p.map(run_one, jobs, chunksize=2)
    json.dump(rows, open(out, "w"))
    print(f"{len(rows)} rows, {time.time() - t0:.0f} s")
