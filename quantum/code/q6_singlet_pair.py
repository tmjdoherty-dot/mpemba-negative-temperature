"""Physical two-like-spin model: Zeeman H = -(w/2)(Z1+Z2) (w = 2 here), intra-pair dipolar relaxation
(isotropic tumbling: independent baths on the Hermitian parts of T_{2,q}, q = 0..2) plus weak uncorrelated
random fields on each spin (strength r) that let the singlet relax. Davies, spectrum finite at T = infinity.
 1. formula check: beta*/beta_b vs -mu/(mu - lam) (mu = energy relaxation rate = 1/T1, lam = slow visible rate)
 2. relaxation curves (trace distance) for starts at T*, -T_b (pi pulse on equilibrium), T = inf, hot positive."""
import numpy as np
from scipy.linalg import expm
from qcore import *

N, d = 2, 4
Sx, Sy, Sz = [0.5 * op(M, i, N) for M in (X, Y, Z) for i in [0]], None, None
I = [{a: 0.5 * op(M, i, N) for a, M in zip('xyz', (X, Y, Z))} for i in range(2)]
Ip = [I[i]['x'] + 1j * I[i]['y'] for i in range(2)]
Im = [I[i]['x'] - 1j * I[i]['y'] for i in range(2)]
dot = sum(I[0][a] @ I[1][a] for a in 'xyz')
T = {0: (3 * I[0]['z'] @ I[1]['z'] - dot) / np.sqrt(6),
     1: -(I[0]['z'] @ Ip[1] + Ip[0] @ I[1]['z']) / 2,
     2: Ip[0] @ Ip[1] / 2}
H = -1.0 * (op(Z, 0, N) + op(Z, 1, N))
E, V = np.linalg.eigh(H)
P = np.kron(X, X)


def bath_ops(r):
    As = [T[0] * 2]
    for q in (1, 2):
        As += [(T[q] + T[q].conj().T), 1j * (T[q] - T[q].conj().T)]
    for i in range(2):
        As += [r * I[i][a] * 2 for a in 'xyz']
    return As


def gibbs(beta):
    w = np.exp(-beta * E - np.max(-beta * E)); w /= w.sum()
    return V @ np.diag(w) @ V.conj().T


def analyse(r, bb):
    L = davies(H, bath_ops(r), bb, 1e-2, spec_fn=spec_fermi)
    lam, VL = modes(L, d)
    kv, vec, deg, _ = slowest_visible(lam, VL, E, V, d)
    cr, _ = realify(overlap_coeffs(vec, (E, V), d))
    z = real_zeros_c(cr, E, bb, bmax=400)
    return L, lam, kv, vec, cr, z


print('1. formula check (mu, lam from beta_b -> 0)')
print(f"{'r':>6} {'mu':>9} {'lam':>9} {'lam/mu':>7} {'pred k':>8} | measured beta*/beta_b at beta_b = 0.05, 0.25, 0.5, 1, 2")
for r in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0]:
    L0, lam0, kv0, vec0, _, _ = analyse(r, 1e-6)
    hv = H.reshape(-1, order='F')
    mu = -np.real(np.vdot(hv, L0.conj().T @ hv) / np.vdot(hv, hv))
    lam_s = -lam0[kv0].real
    Lm = vec0.reshape(d, d, order='F')
    par = np.real(np.vdot(Lm, P @ Lm @ P)) / np.real(np.vdot(Lm, Lm))
    pred = -mu / (mu - lam_s) if (par > 0.5 and lam_s < mu) else np.nan
    ms = []
    for bb in [0.05, 0.25, 0.5, 1.0, 2.0]:
        *_, z = analyse(r, bb)
        zn = z[z < 0]
        ms.append(f"{zn.max()/bb:8.4f}" if len(zn) else '    none')
    print(f"{r:6.2f} {mu:9.5f} {lam_s:9.5f} {lam_s/mu:7.3f} {pred:8.4f} | {' '.join(ms)}   (parity {par:+.2f})")

print('\n2. relaxation, r = 0.2, beta_b = 0.5 (w beta_b = 1)')
for r, bb in [(0.2, 0.5), (0.2, 0.25), (0.05, 0.5)]:
    L, lam, kv, vec, cr, z = analyse(r, bb)
    bstar = z[z < 0].max()
    rho_eq = gibbs(bb)
    starts = {'T* (zero)': bstar, '-T_b (pi on eq.)': -bb, 'T = inf': 0.0,
              'T = 2 T_b': bb / 2, 'T = 1.2 T_b': bb / 1.2}
    ts = np.concatenate([[0], np.logspace(-1, 4.5, 400) / 1e-2 * 1e-2])
    print(f"  r={r} beta_b={bb}: beta*={bstar:.4f} (beta*/beta_b={bstar/bb:.3f}), rates: slow visible {-lam[kv].real:.4g}, next visible faster ones {np.round(-lam[1:6].real,4)}")
    res = {}
    for name, b in starts.items():
        rho0 = gibbs(b).reshape(-1, order='F')
        D = []
        for t in ts:
            rt = (expm(L * t) @ rho0).reshape(d, d, order='F')
            D.append(0.5 * np.abs(np.linalg.eigvalsh(0.5 * (rt + rt.conj().T) - rho_eq)).sum())
        D = np.array(D); res[name] = D
    for eps in [1e-2, 1e-3, 1e-4, 1e-5]:
        tt = {n: (ts[np.where(D > eps)[0][-1] + 1] if (D > eps).any() and np.where(D > eps)[0][-1] + 1 < len(ts) else np.nan) for n, D in res.items()}
        best_pos = np.nanmin([tt['T = inf'], tt['T = 2 T_b'], tt['T = 1.2 T_b']])
        print(f"    eps={eps:g}: " + ', '.join(f"{n}: {v:.4g}" for n, v in tt.items()) + f" | T* vs best hot positive: x{best_pos/tt['T* (zero)']:.2f}")
    print('    initial distances: ' + ', '.join(f"{n}: {D[0]:.3f}" for n, D in res.items()))
