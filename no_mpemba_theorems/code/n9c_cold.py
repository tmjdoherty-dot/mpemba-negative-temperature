"""N9c: cold-bath isotropic edge model with the stable backward-generator solver.
grid_case returns flags for one (d1, d2, Dr, bbW, n); validate() compares with the dense v/sqrt(pi) solver at warm baths."""
import numpy as np
from nc_core import spectrum, a_of_beta, beta_grid, classify, slow_left_sparse
from n2_langevin2d import grid_generator, monotone_2d

def model(d1, d2, n):
    r = (np.arange(n) + .5) / n; yt = r[-1]; X, Y = np.meshgrid(r, r, indexing="ij")
    return (1 + d1) * X**2 + 2 * (1 + d2) * Y**2 - X**2 * (1 - (1 - Y**2 / yt**2) ** 2)

def grid_case(p):
    d1, d2, Dr, bbw, n = p
    V = model(d1, d2, n); W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, Dr, 1.0, 1 / n, bb); E = V.ravel()
    lam, Lv = slow_left_sparse(Rg)
    const_ok = float(np.ptp(Lv[:, 0]))              # first vector should be constant
    l = Lv[:, 1]
    res = float(np.abs(Rg.T @ l - lam[1] * l).max() / abs(lam[1]))   # eigen-residual relative to lambda2 (l has max 1)
    mono = monotone_2d(l, V.shape); l = l * (mono or 1)
    Lm = l.reshape(V.shape); xs_var = np.var(Lm.mean(1)); tot_var = np.var(Lm)      # uniform-weight x-share of l
    l3 = Lv[:, 2].reshape(V.shape); x3 = float(np.var(l3.mean(1)) / np.var(l3))
    betas = beta_grid(bb, W, nb=8001, bmax_W=3000)
    a = a_of_beta(l, E, betas); c = classify(a, betas, bb, rel=1e-3)
    out = dict(d1=d1, d2=d2, Dr=Dr, bbW=bbw, n=n, l_mono=mono != 0, mono_pos=c["mono_pos"], z=len(c["zeros"]),
               weak=bool(c["weak_all"]), gap=float(lam[1] / lam[2]), const_err=const_ok, resid=res, xshare_u=float(xs_var / tot_var), xshare3_u=x3, lam2=float(lam[1]), lam3=float(lam[2]))
    if c["weak_all"]:
        bc = c["bc_all"]; out["depth"] = float(np.abs(a[betas < bc]).min() / abs(a[betas == bc][0])); out["inv"] = abs(bc) / bb
    return out

def validate(p):
    d1, d2, Dr, bbw, n = p
    V = model(d1, d2, n); W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, Dr, 1.0, 1 / n, bb); E = V.ravel()
    lam_d, L_d, _, _ = spectrum(Rg, E, bb)
    lam_s, L_s = slow_left_sparse(Rg)
    ld = L_d[:, 1] / np.abs(L_d[:, 1]).max(); ls = L_s[:, 1]
    ls = ls * np.sign(ls @ ld)
    return dict(bbW=bbw, n=n, lam_rel=float(abs(lam_d[1] / lam_s[1] - 1)), l_maxdiff=float(np.abs(ld - ls).max()))
