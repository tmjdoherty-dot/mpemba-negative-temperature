"""Test the hot-bath formula for the negative-temperature zero:
   H flip-odd (pure Zeeman), slowest Gibbs-visible mode flip-even with rate lam, energy H an eigen-operator
   of the infinite-temperature generator with rate mu  =>  beta*/beta_b -> -mu/(mu - lam)  as beta_b -> 0,
   i.e.  T* = -T_b (1 - lam/mu).  (No zero at leading order if the slow visible mode is flip-odd.)
Like spins (equal h), the same random rank-2 tensor on every pair (permutation symmetric), separate baths
per pair, optional identical one-body terms. Davies with a spectrum finite at T = infinity.
Usage: python q5_mirror_formula.py n_inst"""
import numpy as np, sys, time
from multiprocessing import Pool
from qcore import *

PAULI = [X, Y, Z]
BETAS = [0.01, 0.1, 0.3, 1.0]


def build(N, beta_b, C, onev, onew):
    H = sum(-1.0 * op(Z, i, N) for i in range(N))
    As = []
    for i in range(N):
        for j in range(i + 1, N):
            As.append(sum(C[a, b] * op(PAULI[a], i, N) @ op(PAULI[b], j, N) for a in range(3) for b in range(3)))
    if onev is not None:
        for i in range(N):
            As.append(onew * sum(onev[a] * op(PAULI[a], i, N) for a in range(3)))
    return H, davies(H, As, beta_b, 1e-2, spec_fn=spec_fermi)


def one(args):
    N, onebody, seed = args
    rng = np.random.default_rng(seed)
    d = 2 ** N
    C = rng.normal(size=(3, 3)); C = 0.5 * (C + C.T); C /= np.abs(C).sum()
    onev = rng.normal(size=3) / 3 if onebody else None
    onew = rng.uniform(0.1, 0.6)
    P = np.array([[1.0 + 0j]])
    for _ in range(N): P = np.kron(P, X)
    # infinite-T limit (tiny beta_b)
    H, L0 = build(N, 1e-6, C, onev, onew)
    E, V = np.linalg.eigh(H)
    lam, VL = modes(L0, d)
    # energy as eigen-operator of the adjoint generator: L0^dagger vec(H) = conj(mu) vec(H)
    hv = H.reshape(-1, order='F')
    Lh = L0.conj().T @ hv
    mu_c = np.vdot(hv, Lh) / np.vdot(hv, hv)
    resid = np.linalg.norm(Lh - mu_c * hv) / (abs(mu_c) * np.linalg.norm(hv) + 1e-300)
    mu = -mu_c.real
    kv, vec, deg, s2 = slowest_visible(lam, VL, E, V, d)
    lam_s = -lam[kv].real
    Lm = vec.reshape(d, d, order='F')
    par = np.real(np.vdot(Lm, P @ Lm @ P)) / np.real(np.vdot(Lm, Lm))   # +1 even, -1 odd
    pred = -mu / (mu - lam_s) if (par > 0.5 and lam_s < mu - 1e-9) else np.nan
    meas = []
    for bb in BETAS:
        H, Lb = build(N, bb, C, onev, onew)
        lb, VLb = modes(Lb, d)
        kvb, vecb, degb, _ = slowest_visible(lb, VLb, E, V, d)
        if abs(lb[kvb].imag) > 1e-9: meas.append(np.nan); continue
        cr, _ = realify(overlap_coeffs(vecb, (E, V), d))
        z = real_zeros_c(cr, E, bb, bmax=max(200, 40 / bb))
        zn = z[z < 0]; zp = z[z > 0]
        meas.append(zn[np.argmax(zn)] / bb if len(zn) else (np.inf if len(zp) else np.nan))
    return (resid, par, mu, lam_s, pred, *meas)  # resid: how far H is from an exact mode


if __name__ == '__main__':
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    t0 = time.time()
    with Pool(12) as pool:
        for N in [2, 3]:
            for onebody in [False, True]:
                A = np.array(pool.map(one, [(N, onebody, 7 + 1009 * k + 13 * N + onebody) for k in range(n_inst)], chunksize=20), float)
                resid, par, mu, lam_s, pred = A[:, 0], A[:, 1], A[:, 2], A[:, 3], A[:, 4]
                print(f"N={N} {'+1body' if onebody else '2body only'}: n={n_inst}, energy-mode residual median {np.median(resid):.1e}, "
                      f"slow visible mode even: {np.mean(par>0.5):.2f}, odd: {np.mean(par<-0.5):.2f}, predicted zero (even & lam<mu): {np.mean(np.isfinite(pred)):.2f}")
                for j, bb in enumerate(BETAS):
                    m = A[:, 5 + j]
                    has = np.isfinite(m) & (m < 0)
                    both = has & np.isfinite(pred)
                    err = np.abs(m[both] / pred[both] - 1)
                    fp = np.mean(has[~np.isfinite(pred)]) if (~np.isfinite(pred)).any() else np.nan
                    fn = np.mean(~has[np.isfinite(pred)]) if np.isfinite(pred).any() else np.nan
                    print(f"   beta_b={bb:<5}: neg-T zero {has.mean():.2f}; predicted & found {both.sum()}, rel. error median {np.median(err) if len(err) else np.nan:.2e} "
                          f"90% {np.percentile(err,90) if len(err) else np.nan:.2e}; zero but not predicted {fp:.2f}; predicted but no zero {fn:.2f}; pos-only zero {np.mean(np.isinf(m)):.2f}")
                sys.stdout.flush()
    print(f'time {time.time()-t0:.1f}s on 12 processes')
