"""N7: edge-Rolle test. (a) spins: one slow spin s exactly at the edge (h_s = sum_j J_sj), all others strictly inside,
Gamma_s/Gamma_fast scanned. (b) Langevin: V = g(1+d1) x^2 + k2 y^2 - g x^2 phi(y), phi = 1-(1-y^2/y_top^2)^2 with y_top the
last grid row (exactly degenerate, uniform top row at d1 = 0), k2 = 2 g (1+d2) (dV/dy >= 0), D_x/D_y scanned.
Prediction: weak at beta < 0 -> 100% and a2(T=-0)/a2(T=inf) -> 1 as the slow rate -> 0; T > 0 always monotone."""
import json, sys, itertools, numpy as np
from multiprocessing import Pool
from nc_core import *
from n2_langevin2d import grid_generator, monotone_2d

def spin_case(args):
    k, ratio, seed = args
    rng = np.random.default_rng(seed)
    N = int(rng.choice([2, 3, 4, 6]))
    while True:
        A = np.triu(rng.random((N, N)) < 0.7, 1); A = A + A.T
        if A[0].sum() > 0: break
    J = rng.uniform(0.1, 1, (N, N)); J = np.triu(J, 1); J = (J + J.T) * A
    delta = rng.uniform(0.05, 1, N); delta[0] = 0.0          # spin 0 = slow spin, exactly at the edge
    h = J.sum(1) * (1 + delta)
    Gam = 10 ** rng.uniform(-0.3, 0, N); Gam[0] = ratio
    phi = str(rng.choice(list(PHI))); bbw = float(rng.choice([0.3, 1, 3]))
    E0 = ising_energy(ising_states(N), J, h); W = E0.max() - E0.min(); bb = bbw / W
    R, E, S = ising_generator(J, h, Gam, bb, phi)
    lam, L, Rr, pi = spectrum(R, E, bb)
    n, _ = slowest_visible(lam, L, E); l = L[:, n] * (monotone_in_order(L[:, n], N) or 1)
    return record("spin", dict(k=k, ratio=ratio, N=N), l, E, bb, W)

def lang_case(args):
    k, ratio, d2, bbw, n = args
    r = (np.arange(n) + .5) / n; yt = r[-1]; X, Y = np.meshgrid(r, r, indexing="ij")
    g = 1.0; phi = 1 - (1 - Y**2 / yt**2) ** 2
    V = g * X**2 + 2 * g * (1 + d2) * Y**2 - g * X**2 * phi
    assert np.diff(V, axis=0).min() > -1e-12 and np.diff(V, axis=1).min() > -1e-12
    W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, ratio, 1.0, 1 / n, bb); E = V.ravel()
    lam, L, Rr, pi = spectrum(Rg, E, bb); l = L[:, 1] * (monotone_2d(L[:, 1], V.shape) or 1)
    return record("lang", dict(k=k, ratio=ratio, d2=d2, n=n), l, E, bb, W)

def record(kind, meta, l, E, bb, W):
    betas = beta_grid(bb, W, nb=12001, bmax_W=1e5)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-4)
    i0 = np.argmin(np.abs(betas))
    out = dict(kind=kind, **meta, bbW=bb * W, mono_pos=c["mono_pos"], weak=bool(c["weak_all"]), z=len(c["zeros"]),
               end_ratio=float(a[0] / a[i0]))
    if c["weak_all"]:
        bc = c["bc_all"]; ac = abs(a[betas == bc][0]); out["depth"] = float(np.abs(a[betas < bc]).min() / ac); out["bcW"] = float(bc * W)
        out["peak_over_inf"] = float(ac / abs(a[i0]))
    return out

if __name__ == "__main__":
    part = sys.argv[1]
    if part == "spin":
        jobs = [(k, ratio, 13_000_000 + 1000 * j + k) for j, ratio in enumerate([1e-1, 1e-2, 1e-3, 1e-4]) for k in range(400)]
        fn = spin_case
    else:
        n = int(sys.argv[2])
        jobs = [(0, ratio, d2, bbw, n) for ratio in [1e-1, 1e-2, 1e-3, 1e-4] for d2 in [0.0, 1.0, 3.0] for bbw in [0.3, 1.0, 3.0]]
        fn = lang_case
    with Pool(12) as p:
        rows = p.map(fn, jobs, chunksize=1)
    json.dump(rows, open(f"results/n7_{part}{'_n'+sys.argv[2] if part!='spin' else ''}.json", "w"))
    print("T>0 monotone:", all(r["mono_pos"] for r in rows), " zeros:", sum(r["z"] for r in rows))
    for ratio in [1e-1, 1e-2, 1e-3, 1e-4]:
        R = [r for r in rows if r["ratio"] == ratio]; Wk = [r for r in R if r["weak"]]
        er = np.array([r["end_ratio"] for r in R])
        print(f"slow/fast rate {ratio:g}: weak at beta<0 {len(Wk)}/{len(R)}; a2(-0)/a2(inf) median {np.median(er):.4f} [{er.min():.3f}, {er.max():.3f}]; "
              f"depth median {np.median([r['depth'] for r in Wk]) if Wk else 1:.3f}, deepest {min([r['depth'] for r in Wk], default=1):.3f}; "
              f"peak/|a2(inf)| median {np.median([r['peak_over_inf'] for r in Wk]) if Wk else 1:.3f}")
