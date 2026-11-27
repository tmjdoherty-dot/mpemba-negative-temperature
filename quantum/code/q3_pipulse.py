"""Does the experimentally natural inversion (global pi pulse P on a positive-T Gibbs state) reproduce
the negative-temperature Mpemba zero of the true Gibbs family? Davies generator (Gibbs fixed point),
instances conditioned on having a negative-T zero. Interaction scale s multiplies the flip-even part
(transverse fields g and ZZ couplings J); s = 0 is pure Zeeman, where P rho_beta P = rho_{-beta} exactly.
Usage: python q3_pipulse.py  (12 worker processes)"""
import numpy as np, sys, time
from multiprocessing import Pool
from qcore import *


def one(args):
    N, beta_b, s, seed = args
    rng = np.random.default_rng(seed)
    d = 2 ** N
    P = np.array([[1.0 + 0j]])
    for _ in range(N): P = np.kron(P, X)
    H, Hodd, Heven = random_H(N, rng)
    H = Hodd + s * Heven
    th = rng.uniform(0, np.pi, N); rr = rng.uniform(0.3, 1.0, N)
    As = [rr[i] * (np.cos(th[i]) * op(X, i, N) + np.sin(th[i]) * op(Z, i, N)) for i in range(N)]
    Ls = davies(H, As, beta_b, 10 ** rng.uniform(-3, -1))
    lam, VL = modes(Ls, d)
    E, V = np.linalg.eigh(H)
    kv = None
    for k in range(1, len(lam)):
        c = overlap_coeffs(VL[:, k], (E, V), d)
        if np.abs(c).max() > 1e-6 * np.linalg.norm(VL[:, k]): kv = k; break
    if abs(lam[kv].imag) > 1e-9: return None
    cr, res = realify(overlap_coeffs(VL[:, kv], (E, V), d))
    z = real_zeros_c(cr, E, beta_b)
    zn = z[z < 0]
    if len(zn) == 0: return None
    Kp, Vp = np.linalg.eigh(P @ H @ P)
    cpr, _ = realify(overlap_coeffs(VL[:, kv], (Kp, Vp), d))
    if np.sign(cpr.sum()) != np.sign(cr.sum()): cpr = -cpr
    zp = real_zeros_c(cpr, Kp, None); zp = zp[zp > 0]
    zap = real_zeros_c(cr, E[::-1].copy(), None); zap = zap[zap > 0]
    bstar = zn[np.argmin(np.abs(zn))]            # the zero nearest T = infinity
    scale = abs(a_of_beta(cr, E, np.array([0.0]))[0])   # |a| at T = infinity
    resid = abs(a_of_beta(cpr, Kp, np.array([-bstar]))[0]) / scale   # naive: pi-pulse state at beta0 = |beta*|
    near = zp[np.argmin(np.abs(zp + bstar))] if len(zp) else np.nan
    gs = V[:, 0]; top = V[:, -1]
    endpoint = abs(np.vdot(top, P @ gs)) ** 2
    return (len(zn) % 2, len(zp) % 2, len(zap) % 2, len(zp) > 0, len(zap) > 0, near / (-bstar), resid, endpoint)


if __name__ == '__main__':
    t0 = time.time()
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    with Pool(12) as pool:
        for N in [2, 3]:
            for beta_b in [0.5, 2.0]:
                for s in [0.0, 0.1, 0.3, 1.0]:
                    jobs = [(N, beta_b, s, 7919 * k + 17 * N + int(100 * beta_b) + int(1000 * s)) for k in range(n_inst)]
                    out = [r for r in pool.map(one, jobs, chunksize=50) if r is not None]
                    if not out:
                        print(f'N={N} beta_b={beta_b} s={s}: no negative-T zeros in {n_inst}'); continue
                    A = np.array(out, float)
                    ratio = A[:, 5]; ok = np.isfinite(ratio)
                    print(f'N={N} beta_b={beta_b} s={s:.1f}: {len(A)}/{n_inst} with neg-T zero | '
                          f'pi-pulse zero exists {A[:,3].mean():.2f}, parity agree {np.mean(A[:,0]==A[:,1]):.2f}; '
                          f'anti-passive exists {A[:,4].mean():.2f}, parity agree {np.mean(A[:,0]==A[:,2]):.2f} | '
                          f'beta0*/|beta*| median {np.median(ratio[ok]) if ok.any() else np.nan:.3f} '
                          f'(within 10%: {np.mean(np.abs(ratio[ok]-1)<0.1) if ok.any() else 0:.2f}) | '
                          f'naive residual |a|/|a(T=inf)| median {np.median(A[:,6]):.3f} | <top|P|g>^2 median {np.median(A[:,7]):.3f}')
                    sys.stdout.flush()
    print(f'time {time.time()-t0:.1f}s on 12 processes')
