"""N12: trajectories needed to see the negative-T turn in the Langevin edge model.
Observable: O = l2(X_t) (known from the imposed potential), normalised to unit variance at the bath.
Starts: T_c (turn) and a hotter negative-T start T_h (the dip minimum within |beta| <= 50 beta_b, and a milder one).
Exact mean and variance of O(t) from p(t) = expm(R t) p0. N for a 3-sigma separation of the two means:
N(t) = 9 (var_c + var_h) / (mean_c - mean_h)^2, minimised over t. Also N for T_c vs the T = inf start (reference)."""
import json, itertools, numpy as np
from multiprocessing import Pool
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from nc_core import a_of_beta, gibbs, slow_left_sparse
from n2_langevin2d import grid_generator, monotone_2d
from n9c_cold import model

def one(p):
    d1, r, bbw, n = p
    V = model(d1, 1.0, n); W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, r, 1.0, 1 / n, bb); E = V.ravel()
    lam, Lv = slow_left_sparse(Rg, k=3)
    l = Lv[:, 1]; l = l * (monotone_2d(l, V.shape) or 1)
    pb = gibbs(E, bb); l = (l - pb @ l) / np.sqrt(pb @ (l - pb @ l) ** 2)        # zero mean, unit variance at the bath
    bs = -np.geomspace(1e-3, 50, 3000)[::-1] * bb                              # beta in (-50 beta_b, 0)
    a = np.abs(a_of_beta(l, E, bs)); jc = int(np.argmax(a)); bc = bs[jc]
    if jc == 0 or a[:jc].min() > a[jc] * (1 - 1e-3):
        return dict(d1=d1, r=r, bbW=bbw, n=n, noturn=True)
    hot = bs[:jc]; ah = a[:jc]; jh = int(np.argmin(ah)); bh = hot[jh]
    bm = bs[int(np.argmin(np.abs(a[:jc] - (a[jc] + ah[jh]) / 2)))]             # milder hotter start: halfway dip
    G = csr_matrix(Rg)
    ts = np.geomspace(1e-3, 6, 120) / abs(lam[1])
    def stats(b):
        P = expm_multiply(G, gibbs(E, b), start=0, stop=ts[-1], num=len(ts) + 1, endpoint=True) if False else None
        out_m, out_v = [], []
        p0 = gibbs(E, b)
        prev_t = 0.0; p = p0
        for t in ts:
            p = expm_multiply(G * (t - prev_t), p); prev_t = t
            m = p @ l; out_m.append(m); out_v.append(p @ l**2 - m**2)
        return np.array(out_m), np.array(out_v)
    mc, vc = stats(bc); res = dict(d1=d1, r=r, bbW=bbw, n=n, bc_over_bb=float(bc / bb), peak=float(a[jc]),
                                   lam2=float(lam[1]), lam3=float(lam[2]))
    for lab, b in [("dip", bh), ("half", bm), ("inf", 0.0)]:
        mh, vh = stats(b)
        N = 9 * (vc + vh) / np.maximum((mc - mh) ** 2, 1e-300)
        k = int(np.argmin(N))
        res[lab] = dict(b_over_bb=float(b / bb), a_ratio=float(abs(a_of_beta(l, E, np.array([b]))[0]) / a[jc]),
                        N=float(N[k]), t_lam2=float(ts[k] * abs(lam[1])), sign_late=float(np.sign(np.abs(mc[-1]) - np.abs(mh[-1]))))
    return res

if __name__ == "__main__":
    grid = list(itertools.product([0.0, 0.01, 0.03], [0.1, 0.5], [0.3, 1.0, 3.0], [60]))
    with Pool(8) as p:
        rows = p.map(one, grid)
    json.dump(rows, open("results/n12_measurability.json", "w"))
    print("Langevin edge model (d2 = 1, n = 60). Observable l2(X_t), unit variance at the bath. N = trajectories per start for 3 sigma.")
    print("d1 | r | beta_b W | turn beta_c/beta_b | hotter start beta_h/beta_b (|a2|/peak) -> N, at t*lambda2 | half-dip start -> N | T=inf start -> N")
    for x in rows:
        if x.get("noturn"):
            print(f"{x['d1']} | {x['r']} | {x['bbW']} | no turn within |beta| <= 50 beta_b"); continue
        print(f"{x['d1']} | {x['r']} | {x['bbW']} | {x['bc_over_bb']:.2f} | {x['dip']['b_over_bb']:.2f} ({x['dip']['a_ratio']:.2f}) -> {x['dip']['N']:.3g} at {x['dip']['t_lam2']:.2f} | "
              f"{x['half']['b_over_bb']:.2f} ({x['half']['a_ratio']:.2f}) -> {x['half']['N']:.3g} at {x['half']['t_lam2']:.2f} | {x['inf']['N']:.3g} at {x['inf']['t_lam2']:.2f}")
