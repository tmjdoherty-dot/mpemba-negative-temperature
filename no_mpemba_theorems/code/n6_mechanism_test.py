"""N6: does the equilibrium magnetisation of the slow spin predict the dynamical turn of a2 at beta < 0?
For each n1 instance (regenerated from its seed): slow spin s = largest linear Walsh coefficient of l2 (stored),
test whether <sigma_s>_beta is nonmonotone on beta < 0 (same Lu-Raz threshold); compare with weak_all."""
import json, numpy as np
from n1_spins import make_instance
from nc_core import ising_states, ising_energy, a_of_beta, beta_grid, classify
rows = [r for r in json.load(open("results/n1_modal.json")) if "skip" not in r]
ens_list = list(dict(rand_spread=3000, rand_unif=2000, delta_scan=2000, ring_unif=120, ring_defect=400,
                     ring_fielddefect=400, ctrl_indep=1000, ctrl_meanfield=600))
tab = {}
for r in rows:
    if r["ens"] not in ("rand_spread", "rand_unif", "delta_scan"): continue
    e = ens_list.index(r["ens"])
    J, h, G, phi, bbw, meta = make_instance(r["ens"], r["k"], np.random.default_rng(1_000_000 * (e + 1) + r["k"]))
    S = ising_states(len(h)); E = ising_energy(S, J, h); W = E.max() - E.min(); bb = bbw / W
    betas = beta_grid(bb, W)
    m = a_of_beta(S[:, r["slow_spin"]].astype(float), E, betas)
    m = m - a_of_beta(S[:, r["slow_spin"]].astype(float), E, np.array([bb]))[0]
    pred = classify(m, betas, bb)["weak_all"]
    key = (bool(pred), r["weak_all"]); tab[key] = tab.get(key, 0) + 1
n = sum(tab.values())
print(f"instances {n}")
print(f"  predicted turn & actual turn  : {tab.get((True, True), 0)}")
print(f"  predicted turn & no turn      : {tab.get((True, False), 0)}")
print(f"  no predicted turn & turn      : {tab.get((False, True), 0)}")
print(f"  neither                       : {tab.get((False, False), 0)}")
tp = tab.get((True, True), 0); fp = tab.get((True, False), 0); fn = tab.get((False, True), 0)
print(f"  precision {tp/(tp+fp):.3f}, recall {tp/(tp+fn):.3f}, accuracy {(tp+tab.get((False,False),0))/n:.3f}")
