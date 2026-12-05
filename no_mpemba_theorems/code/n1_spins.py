"""N1: Ohga-Hayakawa-Ito class (ferromagnetic Ising, h_i >= sum_j J_ij, attractive single-flip rates) on the whole
beta line. Theorems to check: a2 monotone on beta > 0 (FKG of pi_beta), no strong zero at any real beta (FKG of
pi_b + monotone tilt). Open question: is a2 nonmonotone at beta < 0? Plus Ohga's finite-time mean-energy test,
controls (independent spins, permutation-symmetric = total order), and the mechanism diagnostic
(slow spin vs strong-field spin)."""
import json, sys, time
import numpy as np
from nc_core import (PHI, ising_states, ising_energy, ising_generator, spectrum, a_of_beta, beta_grid,
                     slowest_visible, classify, monotone_in_order, mean_energy_curves)

BBW = [0.3, 1.0, 3.0, 10.0]


def make_instance(ens, k, rng):
    """Return (J, h, Gam, phi, beta_b W, meta)."""
    meta = {}
    if ens in ("rand_spread", "rand_unif", "delta_scan"):
        N = int(rng.choice([2, 3, 4, 6, 8])) if ens != "delta_scan" else 4
        p = rng.uniform(0.4, 1.0)
        while True:
            A = np.triu(rng.random((N, N)) < p, 1)
            if A.sum():
                break
        J = np.triu(rng.uniform(0.1, 1, (N, N)), 1) * A
        J = J + J.T
        if ens == "delta_scan":
            d = float(rng.choice([0.0, 0.1, 0.3, 1.0, 3.0]))
            delta = np.full(N, d) * rng.uniform(0.8, 1.2, N)
            meta["delta"] = d
        else:
            delta = rng.uniform(0, 1, N) ** 2
        h = J.sum(1) * (1 + delta)
        Gam = 10 ** rng.uniform(-2, 0, N) if ens != "rand_unif" else np.ones(N)
    elif ens == "ring_unif":           # uniform ferro ring, uniform field and rates (translation invariant)
        N = int(rng.choice([4, 6, 8, 10]))
        J = np.zeros((N, N))
        for i in range(N):
            J[i, (i + 1) % N] = J[(i + 1) % N, i] = 1.0
        h = np.full(N, 2.0 * (1 + float(rng.choice([0.0, 0.25, 1.0]))))
        Gam = np.ones(N)
    elif ens == "ring_defect":         # uniform ring with one slow site
        N = int(rng.choice([4, 6, 8, 10]))
        J = np.zeros((N, N))
        for i in range(N):
            J[i, (i + 1) % N] = J[(i + 1) % N, i] = 1.0
        h = np.full(N, 2.0 * (1 + float(rng.choice([0.0, 0.25, 1.0]))))
        Gam = np.ones(N); Gam[0] = 10 ** rng.uniform(-2, -0.5)
    elif ens == "ring_fielddefect":    # uniform ring, one site with a stronger field
        N = int(rng.choice([4, 6, 8, 10]))
        J = np.zeros((N, N))
        for i in range(N):
            J[i, (i + 1) % N] = J[(i + 1) % N, i] = 1.0
        h = np.full(N, 2.0 * (1 + float(rng.choice([0.0, 0.25]))))
        h[0] *= 10 ** rng.uniform(0.2, 1.0)
        Gam = np.ones(N)
    elif ens == "ctrl_indep":          # J = 0: product measure, associated at every beta
        N = int(rng.choice([2, 3, 4, 6]))
        J = np.zeros((N, N))
        h = rng.uniform(0.2, 2, N)
        Gam = 10 ** rng.uniform(-2, 0, N)
    elif ens == "ctrl_meanfield":      # complete graph, uniform: visible sector = magnetisation (total order)
        N = int(rng.choice([3, 4, 6, 8]))
        J = (np.ones((N, N)) - np.eye(N)) * rng.uniform(0.2, 1)
        h = np.full(N, J[0].sum() * (1 + rng.uniform(0, 1) ** 2))
        Gam = np.ones(N)
    else:
        raise ValueError(ens)
    phi = str(rng.choice(list(PHI)))
    bbw = float(rng.choice(BBW))
    return J, h, Gam, phi, bbw, meta


def run_one(args):
    ens, k, seed = args
    rng = np.random.default_rng(seed)
    J, h, Gam, phi, bbw, meta = make_instance(ens, k, rng)
    N = len(h)
    S = ising_states(N)
    E0 = ising_energy(S, J, h)
    W = E0.max() - E0.min()
    beta_b = bbw / W
    R, E, S = ising_generator(J, h, Gam, beta_b, phi)
    lam, L, Rr, pi = spectrum(R, E, beta_b)
    n, degen = slowest_visible(lam, L, E)
    rec = dict(ens=ens, k=k, N=N, phi=phi, bbW=bbw, **meta)
    if n is None:
        rec["skip"] = "no visible mode"; return rec
    l = L[:, n].copy()
    # orient: l increasing in the order if monotone
    mono = monotone_in_order(l, N)
    if mono == -1:
        l = -l
    rec.update(n_mode=int(n), degen=bool(degen), l_mono=int(mono != 0), lam2_ratio=float(lam[n] / lam[1]))
    betas = beta_grid(beta_b, W)
    a = a_of_beta(l, E, betas)
    c = classify(a, betas, beta_b)
    rec.update(mono_pos=c["mono_pos"], weak_pos=bool(c["weak_pos"]), weak_all=bool(c["weak_all"]),
               z_pos=len(c["zeros_pos"]), z_neg=len(c["zeros_neg"]), z_cold=len(c["zeros_cold"]))
    # FKG prediction: a < 0 on the whole hot side (l increasing, E decreasing in the order)
    hot = betas < beta_b * (1 - 1e-6)
    rec["hot_sign_fixed"] = bool(np.all(a[hot] < 0) or np.all(a[hot] > 0))
    if c["weak_all"]:
        bc = c["bc_all"]; ac = abs(a[betas == bc][0])
        rec.update(bcW=float(bc * W), depth=float(np.abs(a[betas < bc]).min() / ac),
                   ainf_ratio=float(abs(a[0]) / ac))
    # mechanism: linear Walsh coefficients of l (Gibbs-independent: uniform average)
    ci = (S * l[:, None]).mean(0)
    rec["slow_spin"] = int(np.argmax(np.abs(ci)))
    rec["field_spin"] = int(np.argmax(h))
    rec["mismatch"] = bool(rec["slow_spin"] != rec["field_spin"])
    rec["ci_ratio"] = float(np.sort(np.abs(ci))[-1] / max(np.abs(ci[np.argmax(h)]), 1e-300))
    # Ohga finite-time mean-energy test
    bpos = beta_b * np.array([0.0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.95])
    bneg = -np.array([0.05, 0.1, 0.2, 0.5, 1, 2, 3, 5, 8, 12, 20, 40, 80]) / W
    bset = np.sort(np.concatenate([bneg, bpos]))
    ts = np.logspace(-4, 2, 241) / abs(lam[n])
    D = mean_energy_curves(lam, L, Rr, E, bset, ts)        # rows: increasing beta (hotter first)
    tol = 1e-9 * np.abs(D).max()
    cross_pos = cross_neg = False
    for i in range(len(bset)):
        for j in range(i + 1, len(bset)):
            if np.any(D[i] < D[j] - tol):                   # hotter start lower in energy at some t
                if bset[i] >= 0:
                    cross_pos = True
                else:
                    cross_neg = True
    rec.update(Ecross_pos=cross_pos, Ecross_neg=cross_neg)
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    counts = dict(rand_spread=3000, rand_unif=2000, delta_scan=2000, ring_unif=120, ring_defect=400,
                  ring_fielddefect=400, ctrl_indep=1000, ctrl_meanfield=600)
    scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    out = sys.argv[2] if len(sys.argv) > 2 else "results/n1_rows.json"
    jobs = []
    for e, (ens, m) in enumerate(counts.items()):
        for k in range(max(1, int(m * scale))):
            jobs.append((ens, k, 1_000_000 * (e + 1) + k))
    t0 = time.time()
    with Pool(12) as p:
        rows = p.map(run_one, jobs, chunksize=8)
    json.dump(rows, open(out, "w"))
    print(f"{len(rows)} rows, {time.time() - t0:.0f} s")
