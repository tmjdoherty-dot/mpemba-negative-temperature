"""N1b: two spins, J = 1, h_i = 1 + d_i. Where is a2 nonmonotone at beta < 0? Dense scan over (d1, d2, rate ratio,
bath, phi). Reports the largest min(d) with a weak effect, and depth."""
import numpy as np, itertools, json
from nc_core import *
J = np.array([[0, 1.], [1, 0]])
res = []
ds = [0, 0.003, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]
gr = 10 ** np.linspace(-4, 4, 33)
for d1, d2, g, phi, bbw in itertools.product(ds, ds, gr, list(PHI), [0.1, 0.3, 1, 3, 10, 30]):
    h = np.array([1 + d1, 1 + d2]); Gam = np.array([1.0, g])
    E0 = ising_energy(ising_states(2), J, h); W = E0.max() - E0.min(); bb = bbw / W
    R, E, S = ising_generator(J, h, Gam, bb, phi)
    lam, L, Rr, pi = spectrum(R, E, bb)
    l = L[:, 1] * monotone_in_order(L[:, 1], 2)
    betas = beta_grid(bb, W, nb=8001, bmax_W=2000)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-4)
    dep = None
    if c["weak_all"]:
        bc = c["bc_all"]; dep = float(np.abs(a[betas < bc]).min() / abs(a[betas == bc][0]))
    res.append((d1, d2, g, phi, bbw, bool(c["weak_all"]), bool(c["mono_pos"]), len(c["zeros"]), dep, float(c["bc_all"] * W) if c["weak_all"] else None))
json.dump(res, open("results/n1b_two_spin.json", "w"))
r = res
print("total", len(r), "weak", sum(x[5] for x in r), "mono_pos all", all(x[6] for x in r), "zeros", sum(x[7] > 0 for x in r))
for d in ds:
    sub = [x for x in r if min(x[0], x[1]) == d]
    w = [x for x in sub if x[5]]
    print(f"min d = {d}: weak {len(w)}/{len(sub)}", ("deepest " + f"{min(x[8] for x in w):.3f}") if w else "")
print("weak needs which spin near boundary? (d_slow vs d_fast)")
w = [x for x in r if x[5]]
# spin 2 has rate g; slow spin = 2 if g<1
cnt = {}
for x in w:
    slow = 1 if x[2] < 1 else 0
    key = ("slow spin at boundary" if [x[0], x[1]][slow] < [x[0], x[1]][1 - slow] else "fast spin at boundary" if [x[0], x[1]][slow] > [x[0], x[1]][1 - slow] else "equal")
    cnt[key] = cnt.get(key, 0) + 1
print(cnt)
print("rate ratio range of weak:", min(min(x[2], 1 / x[2]) for x in w))
