"""N3: (a) adiabatic threshold constant; (b) worked 2-spin example; (c) deepest 2D-Langevin C+ example at n = 60.
For each example: a2 curve landmarks and L1 relaxation times of the Mpemba pair (both starts at negative T)."""
import json, numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import expm
from nc_core import *
from n2_langevin2d import grid_generator, monotone_2d

sig = lambda y: 1 / (1 + np.exp(-y))
F = lambda y: -2 * (1 - sig(y)) * (y * sig(y) - 1)
o = minimize_scalar(F, bounds=(0.5, 6), method="bounded", options=dict(xatol=1e-12))
print(f"(a) delta* = max_y 2(1-s)(ys-1) = {-o.fun:.6f} at y = {o.x:.6f}")

def report(name, Rg, E, l, beta_b, W, betas):
    a = a_of_beta(l, E, betas); c = classify(a, betas, beta_b, rel=1e-4)
    bc = c["bc_all"]; ac = abs(a[betas == bc][0])
    hot = betas < bc; j = np.argmin(np.abs(a[hot])); bd = betas[hot][j]
    print(f"{name}: T_b W^-1 = {1/(beta_b*W):.3f}; a2 monotone on beta>0: {c['mono_pos']}; zeros: {len(c['zeros'])}")
    print(f"  turn (largest |a2| locally) at beta_c W = {bc*W:.3f} (T_c = {1/(bc*W):.4f} W); dip at beta_d W = {bd*W:.3f} (T_d = {1/(bd*W):.4f} W), |a2(d)|/|a2(c)| = {abs(a[hot][j])/ac:.4f}")
    print(f"  |a2| at T=inf: {abs(a[np.argmin(np.abs(betas))])/ac:.4f} of |a2(c)|; at T=-0: {abs(a[0])/ac:.4f}")
    lam, L, Rr, pi = spectrum(Rg, E, beta_b)
    ts = np.logspace(-2, 3.5, 400) / abs(lam[1])
    out = {}
    for lab, b in [("c", bc), ("d (hotter)", bd)]:
        p0 = gibbs(E, b)
        A = (L.T @ p0); A[0] = 0
        dist = np.array([np.abs(Rr @ (A * np.exp(lam * t))).sum() for t in ts])
        out[lab] = dist
    dc, dd = out["c"], out["d (hotter)"]
    k = np.where(dd < dc)[0]
    print(f"  L1 at t=0: c {dc[0]:.3f}, d {dd[0]:.3f}; hotter start d is closer from t*lambda2 = {ts[k[0]]*abs(lam[1]):.3f}" if len(k) else "  no crossing in window")
    for eps in [1e-2, 1e-3, 1e-4]:
        tc = ts[np.argmax(dc < eps)] if np.any(dc < eps) else np.nan; td = ts[np.argmax(dd < eps)] if np.any(dd < eps) else np.nan
        print(f"   time to L1 < {eps:g}: c {tc*abs(lam[1]):.3f}, d {td*abs(lam[1]):.3f} (units 1/lambda2); ratio {tc/td:.3f}")
    return a

# (b) two spins, slow spin exactly at the class edge
J = np.array([[0, 1.], [1, 0]]); h = np.array([1.0, 2.0]); Gam = np.array([0.01, 1.0])
E0 = ising_energy(ising_states(2), J, h); W = E0.max() - E0.min(); bb = 1.0 / W
Rg, E, S = ising_generator(J, h, Gam, bb, "glauber")
lam, L, Rr, pi = spectrum(Rg, E, bb); l = L[:, 1] * monotone_in_order(L[:, 1], 2)
print("\n(b) two spins: J = 1, h_slow = 1 (edge), h_fast = 2, Gamma_slow/Gamma_fast = 0.01, Glauber, beta_b W = 1")
report("two-spin", Rg, E, l, bb, W, beta_grid(bb, W, nb=20001, bmax_W=2000))
# (c) deepest Langevin C+ case
rows = [r for r in json.load(open("results/n2c_modal.json")) if r["ens"] == "C+" and r["ngrid"] == 60 and r.get("weak_all")]
r = min(rows, key=lambda x: x["depth"])
k1, k2, c1, c2, g, D1, D2 = r["params"]
print(f"\n(c) Langevin C+ deepest: k1={k1:.4f} k2={k2:.4f} c1={c1:.4f} c2={c2:.4f} g={g:.4f} (d1={r['d1']:.4g}, d2={r['d2']:.3f}) D1={D1:.4g} D2={D2:.4g} beta_b W={r['bbW']}")
n = 60; rr = (np.arange(n) + .5) / n; R1, R2 = np.meshgrid(rr, rr, indexing="ij")
V = k1 * R1**2 + k2 * R2**2 + c1 * R1**4 + c2 * R2**4 - g * R1**2 * R2**2
W = V.max() - V.min(); bb = r["bbW"] / W
Rg = grid_generator(V, D1, D2, 1 / n, bb); E = V.ravel()
lam, L, Rr, pi = spectrum(Rg, E, bb); l = L[:, 1] * monotone_2d(L[:, 1], V.shape)
report("langevin", Rg, E, l, bb, W, beta_grid(bb, W, nb=20001, bmax_W=300))
