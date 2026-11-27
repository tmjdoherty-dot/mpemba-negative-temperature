"""Random few-qubit systems, bath coupling through X_1 (+ Z_N for N=3, + local sigma^- for 'local'),
none of which commute with H. Three generators. For each instance:
  - slowest mode: real or complex? visible to the Gibbs family (nonzero H-diagonal) or not?
  - slowest VISIBLE mode: real -> zeros of a(beta) on the whole line, sign rule check;
                          complex -> depth of the closest approach of |a(beta)| to 0 on beta < 0.
  - inversion protocols for the visible real mode: (i) Gibbs beta<0, (ii) anti-passive family
    (populations of rho_{beta0} reversed in the H eigenbasis), (iii) global pi pulse P rho_{beta0} P.
Usage: python q2_generic.py N n_inst"""
import numpy as np, sys, time
from qcore import *

N = int(sys.argv[1]) if len(sys.argv) > 1 else 2
n_inst = int(sys.argv[2]) if len(sys.argv) > 2 else 400
d = 2 ** N
P = np.array([[1.0 + 0j]])
for _ in range(N):
    P = np.kron(P, X)

t0 = time.time()
for beta_b in [0.5, 2.0]:
    for model in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['davies', 'redfield', 'local']):
        rng = np.random.default_rng(1000 * N + int(10 * beta_b))
        st = dict(n=0, slow_complex=0, slow_invisible=0, vis_complex=0, vis_real=0, imag_bad=0,
                  neg0=0, pos0=0, rule_ok=0, rule_n=0, bound_ok=0, nearmiss=[],
                  ap_par=0, pp_par=0, pp_n=0, neg_ap=0, neg_pp=0, shift=[])
        for it in range(n_inst):
            H, Hodd, Heven = random_H(N, rng)
            alpha = 10 ** rng.uniform(-3, -1)
            th = rng.uniform(0, np.pi, N); rr = rng.uniform(0.3, 1.0, N)
            As = [rr[i] * (np.cos(th[i]) * op(X, i, N) + np.sin(th[i]) * op(Z, i, N)) for i in range(N)]
            if model == 'davies':
                Ls = davies(H, As, beta_b, alpha)
            elif model == 'redfield':
                Ls = redfield(H, As, beta_b, alpha)
            else:
                hs = -np.real(np.diag(Hodd))  # not used directly; use field strengths:
                hs = [abs(np.real(np.trace(Hodd @ op(Z, i, N)))) / d for i in range(N)]
                Ls = local_lindblad(H, N, hs, beta_b, alpha)
            lam, VL = modes(Ls, d)
            E, V = np.linalg.eigh(H)
            st['n'] += 1
            # skip the stationary mode (index 0)
            k2 = 1
            if abs(lam[k2].imag) > 1e-9 * abs(lam[k2].real) + 1e-12:
                st['slow_complex'] += 1
            # find slowest visible mode
            kv = None
            for k in range(1, len(lam)):
                c = overlap_coeffs(VL[:, k], (E, V), d)
                if np.abs(c).max() > 1e-6 * np.linalg.norm(VL[:, k]):
                    kv = k; break
            if kv != 1:
                st['slow_invisible'] += 1
            c = overlap_coeffs(VL[:, kv], (E, V), d)
            is_cplx = abs(lam[kv].imag) > 1e-9 * abs(lam[kv].real) + 1e-12
            if is_cplx:
                st['vis_complex'] += 1
                bs = -np.linspace(1e-3, 30, 6000)
                a = np.abs(a_of_beta(c, E, bs))
                st['nearmiss'].append(a.min() / np.abs(a_of_beta(c, E, np.linspace(-30, 30, 6001))).max())
                continue
            st['vis_real'] += 1
            cr, res = realify(c)
            if res > 1e-6:
                st['imag_bad'] += 1
            # Gibbs-family zeros (the trivial zero sits at the steady state only if the fixed point is Gibbs)
            fixed_is_gibbs = model == 'davies'
            z = real_zeros_c(cr, E, beta_b if fixed_is_gibbs else None)
            if not fixed_is_gibbs:
                # drop the zero closest to beta_b if it is within 5% (approximate Gibbs fixed point)
                if len(z):
                    j = np.argmin(np.abs(z - beta_b))
                    if abs(z[j] - beta_b) < 0.05 * beta_b: z = np.delete(z, j)
            zn, zp = z[z < 0], z[z > 0]
            st['neg0'] += len(zn) > 0; st['pos0'] += len(zp) > 0
            S, s_ground, s_top = level_sign_changes(cr, E)
            s0 = np.sign(cr.sum())
            # sign rule on (-inf, 0): odd # zeros <=> sign c_top != sign sum c
            if abs(cr.sum()) > 1e-8 * np.abs(cr).max():
                st['rule_n'] += 1
                st['rule_ok'] += ((len(zn) % 2) == 1) == (s_top != s0)
            nz_all = len(z) + (1 if fixed_is_gibbs or True else 0)
            st['bound_ok'] += (len(z) + 1) <= S + 1e-9 or len(z) <= S
            # inversion protocols: anti-passive (reverse populations) and global pi pulse
            Erev = E.copy()
            # anti-passive state of rho_{beta0}: populations e^{-beta0 E_j} placed on level n-1-j
            # => family exp(-beta0 K) with K_k = E_{n-1-k} on eigvector k
            K_ap = E[::-1].copy()
            z_ap = real_zeros_c(cr, K_ap, None)
            z_ap = z_ap[z_ap > 0]
            # pi pulse: rho = P exp(-beta0 H) P / Z = exp(-beta0 PHP)/Z
            Kp, Vp = np.linalg.eigh(P @ H @ P)
            cp = overlap_coeffs(VL[:, kv], (Kp, Vp), d)
            cpr, _ = realify(cp)
            # keep the same overall sign convention as cr (compare values at beta=0: identical state)
            if np.sign(cpr.sum()) != np.sign(cr.sum()): cpr = -cpr
            z_pp = real_zeros_c(cpr, Kp, None)
            z_pp = z_pp[z_pp > 0]
            st['ap_par'] += (len(z_ap) % 2) == (len(zn) % 2)
            st['pp_par'] += (len(z_pp) % 2) == (len(zn) % 2)
            st['pp_n'] += 1
            st['neg_ap'] += len(z_ap) > 0; st['neg_pp'] += len(z_pp) > 0
            if len(zn) == 1 and len(z_pp) == 1:
                st['shift'].append(z_pp[0] / (-zn[0]))
        n = st['n']; vr = max(st['vis_real'], 1)
        nm = np.array(st['nearmiss'])
        sh = np.array(st['shift'])
        print(f"N={N} beta_b={beta_b} {model:8s} n={n}: slow complex {st['slow_complex']/n:.2f}, slow invisible to Gibbs {st['slow_invisible']/n:.2f}, "
              f"slowest visible complex {st['vis_complex']/n:.3f}")
        print(f"   real visible ({st['vis_real']}): neg-T zero {st['neg0']/vr:.3f}, pos-T zero {st['pos0']/vr:.3f}, "
              f"sign rule {st['rule_ok']}/{st['rule_n']}, Laguerre bound {st['bound_ok']}/{vr}, non-hermitian {st['imag_bad']}")
        print(f"   inversion: anti-passive zero {st['neg_ap']/vr:.3f} parity-agree {st['ap_par']}/{st['pp_n']}; "
              f"pi-pulse zero {st['neg_pp']/vr:.3f} parity-agree {st['pp_par']}/{st['pp_n']}; "
              f"beta0*/|beta*| (single zeros, n={len(sh)}): median {np.median(sh) if len(sh) else np.nan:.3f}, "
              f"IQR {np.percentile(sh,25) if len(sh) else np.nan:.3f}-{np.percentile(sh,75) if len(sh) else np.nan:.3f}")
        if len(nm):
            print(f"   complex visible: min|a| on beta<0 / max|a|: median {np.median(nm):.3f}, 10% {np.percentile(nm,10):.3f}, <0.01: {np.mean(nm<0.01):.3f}")
        sys.stdout.flush()
print(f"time {time.time()-t0:.1f}s")
