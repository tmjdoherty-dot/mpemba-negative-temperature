"""Zeeman-only Hamiltonian H = -sum h_i Z_i (so a global pi pulse gives the EXACT negative-temperature
Gibbs state, P rho_beta P = rho_{-beta}), relaxation through two-body (dipolar-like) bath operators,
optionally plus one-body ones. Davies. How often is there a strong zero at negative / positive T?
Cases: hetero (random h_i), homo (equal h_i, exchange symmetry), for N = 2, 3.
Usage: python q4_zeeman_correlated.py n_inst"""
import numpy as np, sys, time
from multiprocessing import Pool
from qcore import *

PAULI = [X, Y, Z]


def one(args):
    N, beta_b, homo, onebody, seed = args
    rng = np.random.default_rng(seed)
    d = 2 ** N
    h = np.full(N, 1.0) if homo else rng.uniform(0.3, 1.5, N)
    H = sum(-h[i] * op(Z, i, N) for i in range(N))
    As = []
    for i in range(N):
        for j in range(i + 1, N):
            C = rng.normal(size=(3, 3))          # random rank-2 tensor coupling (dipolar-like)
            A = sum(C[a, b] * op(PAULI[a], i, N) @ op(PAULI[b], j, N) for a in range(3) for b in range(3))
            As.append(rng.uniform(0.3, 1.0) * A / np.abs(C).sum())
    if onebody:
        for i in range(N):
            v = rng.normal(size=3)
            As.append(rng.uniform(0.1, 0.5) * sum(v[a] * op(PAULI[a], i, N) for a in range(3)) / np.abs(v).sum())
    Ls = davies(H, As, beta_b, 1e-2)
    lam, VL = modes(Ls, d)
    E, V = np.linalg.eigh(H)
    kv, vec, deg, s2 = slowest_visible(lam, VL, E, V, d)
    slow_inv = kv != 1
    cr, _ = realify(overlap_coeffs(vec, (E, V), d))
    z = real_zeros_c(cr, E, beta_b)
    zn, zp = z[z < 0], z[z > 0]
    S, _, _ = level_sign_changes(cr, E)
    bz = zn[np.argmax(zn)] if len(zn) else np.nan      # negative zero nearest T = +-inf (beta=0)
    gap = (lam[kv + 1].real / lam[kv].real) if kv + 1 < len(lam) else np.nan
    return (len(zn) > 0, len(zp) > 0, slow_inv, S, bz * beta_b if np.isfinite(bz) else np.nan, bz, gap)


if __name__ == '__main__':
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    t0 = time.time()
    with Pool(12) as pool:
        for N in [2, 3]:
            for homo in [False, True]:
                for onebody in [False, True]:
                    for beta_b in [0.5, 2.0]:
                        jobs = [(N, beta_b, homo, onebody, 104729 * k + 31 * N + 7 * homo + 3 * onebody + int(10 * beta_b)) for k in range(n_inst)]
                        A = np.array(pool.map(one, jobs, chunksize=50), float)
                        bz = A[:, 5][np.isfinite(A[:, 5])]
                        print(f"N={N} {'homo ' if homo else 'hetero'} {'+1body' if onebody else '2body '} beta_b={beta_b}: "
                              f"neg-T zero {A[:,0].mean():.3f}  pos-T zero {A[:,1].mean():.3f}  slowest invisible {A[:,2].mean():.2f}  "
                              f"S>=2 {np.mean(A[:,3]>=2):.2f} | beta*/beta_b median {np.median(bz)/beta_b if len(bz) else np.nan:.2f} "
                              f"IQR {np.percentile(bz,25)/beta_b if len(bz) else np.nan:.2f}..{np.percentile(bz,75)/beta_b if len(bz) else np.nan:.2f}")
                        sys.stdout.flush()
    print(f'time {time.time()-t0:.1f}s on 12 processes')
