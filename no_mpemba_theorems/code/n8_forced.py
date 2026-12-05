"""N8: forced-turn criterion r = |a2(T=-0)| / |a2(T=inf)| (top-level average of l2 vs uniform average).
r <= 1 forces a turn at beta < 0 in a monotone class. Compare with the observed weak flag across spins (n1),
exclusion (n4, n4b) and Langevin C+ (n2)."""
import json, sys, numpy as np
from multiprocessing import Pool
from nc_core import *

def ratio_from(l, E, tol=1e-9):
    top = E > E.max() - tol * (E.max() - E.min())
    return abs(l[top].mean()) / abs(l.mean() - 0) if abs(l.mean()) > 0 else np.inf

def spin(r):
    from n1_spins import make_instance
    ens = list(dict(rand_spread=0, rand_unif=0, delta_scan=0, ring_unif=0, ring_defect=0, ring_fielddefect=0, ctrl_indep=0, ctrl_meanfield=0))
    e = ens.index(r["ens"])
    J, h, G, phi, bbw, meta = make_instance(r["ens"], r["k"], np.random.default_rng(1_000_000 * (e + 1) + r["k"]))
    E0 = ising_energy(ising_states(len(h)), J, h); W = E0.max() - E0.min(); bb = bbw / W
    R, E, S = ising_generator(J, h, G, bb, phi); lam, L, Rr, pi = spectrum(R, E, bb)
    n, _ = slowest_visible(lam, L, E); l = L[:, n]
    # a2(beta) = sum l pi_beta; a2(-0) = mean of l over top level, a2(inf) = mean of l (uniform)
    return dict(src="spin", ens=r["ens"], weak=r["weak_all"], r=ratio_from(l, E))

def excl(r):
    from n4_exclusion import build
    import n4_exclusion as m
    return None

if __name__ == "__main__":
    out = []
    rows = [r for r in json.load(open("results/n1_modal.json")) if "skip" not in r]
    with Pool(12) as p:
        out += p.map(spin, rows, chunksize=16)
    json.dump(out, open("results/n8_spin.json", "w"))
    for ens in ["rand_spread", "rand_unif", "delta_scan", "ring_unif", "ctrl_indep", "ctrl_meanfield"]:
        R = [x for x in out if x["ens"] == ens]
        forced = [x for x in R if x["r"] <= 1 + 1e-9]
        w = [x for x in R if x["weak"]]
        print(f"{ens:15s} n={len(R)}: forced (r<=1) {len(forced)}; forced & weak {sum(x['weak'] for x in forced)}; "
              f"weak total {len(w)}; weak but not forced {sum(x['r']>1+1e-9 for x in w)}; median r (weak) {np.median([x['r'] for x in w]) if w else float('nan'):.3f}, (not weak) {np.median([x['r'] for x in R if not x['weak']]):.3f}")
