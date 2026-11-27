"""Quantum core: few-qubit Hamiltonians, Davies / Bloch-Redfield / local Lindblad generators,
left eigen-operators, and the overlap a_k(beta) = Tr(L_k rho_beta) over the whole real beta line."""
import numpy as np

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
SM = np.array([[0, 1], [0, 0]], complex)   # |1>(Z=-1, higher energy for H ~ -hZ) -> |0>: lowers energy


def op(single, site, N):
    out = np.array([[1.0 + 0j]])
    for k in range(N):
        out = np.kron(out, single if k == site else I2)
    return out


def random_H(N, rng, h=(0.5, 1.5), g=(0.0, 0.6), J=(-0.6, 0.6)):
    """H = -sum h_i Z_i + sum g_i X_i + sum_{i<j} J_ij Z_i Z_j  (Zeeman part is flip-odd)."""
    d = 2 ** N
    Hodd = np.zeros((d, d), complex); Heven = np.zeros((d, d), complex)
    for i in range(N):
        Hodd += -rng.uniform(*h) * op(Z, i, N)
        Heven += rng.uniform(*g) * op(X, i, N)
        for j in range(i + 1, N):
            Heven += rng.uniform(*J) * op(Z, i, N) @ op(Z, j, N)
    return Hodd + Heven, Hodd, Heven


def spec(omega, beta_b, alpha=1.0, wc=10.0):
    """Ohmic bath, detailed balance gamma(-w) = exp(-beta_b w) gamma(w) (w > 0: emission)."""
    w = np.asarray(omega, float)
    out = np.empty_like(w)
    small = np.abs(w) < 1e-10
    ws = w[~small]
    out[~small] = 2 * np.pi * alpha * ws * np.exp(-np.abs(ws) / wc) / (-np.expm1(-beta_b * ws))
    out[small] = 2 * np.pi * alpha / beta_b
    return out


def sup_left(A):  return np.kron(np.eye(A.shape[0]), A)       # vec(A rho)  (column stacking)
def sup_right(B): return np.kron(B.T, np.eye(B.shape[0]))     # vec(rho B)


def dissipator(Lj, rate=1.0):
    LdL = Lj.conj().T @ Lj
    return rate * (np.kron(Lj.conj(), Lj) - 0.5 * sup_left(LdL) - 0.5 * sup_right(LdL))


def liouv_H(H):
    return -1j * (sup_left(H) - sup_right(H))


def davies(H, As, beta_b, alpha=1.0, tol=1e-8, spec_fn=None):
    E, V = np.linalg.eigh(H)
    d = len(E)
    Lsup = liouv_H(H)
    W = E[None, :] - E[:, None]            # W[i,j] = E_j - E_i : jump j -> i releases W
    freqs = np.unique(np.round(W.ravel(), 7))
    for A in As:
        Ae = V.conj().T @ A @ V
        for w in freqs:
            mask = np.abs(W - w) < 1e-6
            Aw = np.where(mask, Ae, 0)
            if np.abs(Aw).max() < tol:
                continue
            Aw_full = V @ Aw @ V.conj().T
            g = spec([w], beta_b, alpha)[0] if spec_fn is None else spec_fn(w, beta_b, alpha)
            Lsup = Lsup + dissipator(Aw_full, g)
    return Lsup


def redfield(H, As, beta_b, alpha=1.0):
    """Bloch-Redfield (non-secular, no Lamb shift): D(rho) = Lam rho A + A rho Lam^+ - A Lam rho - rho Lam^+ A,
    Lam_ij = A_ij * gamma(E_j - E_i)/2 in the energy basis."""
    E, V = np.linalg.eigh(H)
    W = E[None, :] - E[:, None]
    Lsup = liouv_H(H)
    G = spec(W.ravel(), beta_b, alpha).reshape(W.shape) / 2
    for A in As:
        Ae = V.conj().T @ A @ V
        Lam = V @ (Ae * G) @ V.conj().T
        Ld = Lam.conj().T
        Lsup = Lsup + (np.kron(A.T, Lam) + np.kron(Ld.T, A) - sup_left(A @ Lam) - sup_right(Ld @ A))
    return Lsup


def local_lindblad(H, N, hs, beta_b, alpha=1.0):
    """Each qubit i: sigma^-_i at rate gamma(2h_i), sigma^+_i at gamma(-2h_i) (local detailed balance)."""
    Lsup = liouv_H(H)
    for i in range(N):
        s = op(SM, i, N)
        w = 2 * hs[i]
        Lsup = Lsup + dissipator(s, spec([w], beta_b, alpha)[0]) + dissipator(s.conj().T, spec([-w], beta_b, alpha)[0])
    return Lsup


def modes(Lsup, d):
    """Eigenvalues sorted by decreasing real part, left eigen-operators as d x d matrices."""
    lam, VL = np.linalg.eig(Lsup.conj().T)     # left eigvecs: L^dagger l = conj(lam) l
    lam = lam.conj()
    order = np.argsort(-lam.real)
    lam, VL = lam[order], VL[:, order]
    Ls = [VL[:, k].conj().reshape(d, d, order='F') for k in range(len(lam))]
    # Tr(L rho) = sum conj(l)_vec * rho_vec -> with L = conj(l) reshaped, Tr(L^T rho)...; use explicit:
    return lam, VL


def overlap_coeffs(lvec, Kbasis, d):
    """a(beta) Z = sum_k c_k exp(-beta K_k) for a family rho = exp(-beta K)/Z, K = Vk diag(Kk) Vk^dag.
    lvec is the left eigvector (vec form) with overlap <l, rho> = sum conj(l) vec(rho)."""
    Kk, Vk = Kbasis
    Lmat = lvec.reshape(d, d, order='F')          # <l,rho> = Tr(Lmat^dag rho)
    M = Vk.conj().T @ Lmat.conj().T @ Vk          # Tr(Lmat^dag Vk D Vk^dag) = sum_k D_k (Vk^dag Lmat^dag Vk)_kk
    return np.diag(M).copy()


def realify(c):
    """Fix the global phase so the coefficients are as real as possible; return (real c, imag residual)."""
    j = np.argmax(np.abs(c))
    c2 = c * np.exp(-1j * np.angle(c[j]))
    return c2.real, np.abs(c2.imag).max() / (np.abs(c2).max() + 1e-300)


def a_of_beta(c, K, betas):
    Xm = -np.outer(betas, K)
    Xm = Xm - Xm.max(axis=1, keepdims=True)
    P = np.exp(Xm)
    return (P @ c) / P.sum(axis=1)


def real_zeros_c(c, K, beta_b, bmax=60.0, nb=20001, skip_trivial=True):
    u = np.linspace(-1, 1, nb)
    betas = np.sinh(u * np.arcsinh(bmax / 0.02)) * 0.02
    f = a_of_beta(c, K, betas)
    s = np.sign(f)
    idx = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (betas[idx] + betas[idx + 1])
    if skip_trivial and beta_b is not None and len(z):
        j = np.argmin(np.abs(z - beta_b))
        if abs(z[j] - beta_b) < 2e-2 * max(1, abs(beta_b)):
            z = np.delete(z, j)
    return z


def level_sign_changes(c, K, rel=1e-9, tol=1e-7):
    o = np.argsort(K)
    Ks, cs = K[o], c[o]
    g = [cs[0]]; last = Ks[0]
    for k, v in zip(Ks[1:], cs[1:]):
        if abs(k - last) < tol: g[-1] += v
        else: g.append(v); last = k
    g = np.array(g)
    g = g[np.abs(g) > rel * np.abs(g).max()]
    sg = np.sign(g)
    return int(np.sum(sg[1:] != sg[:-1])), sg[0], sg[-1]


def spec_fermi(w, beta_b, alpha=1.0, wc=10.0):
    """Finite at T = infinity: gamma(w) = 2 pi alpha e^{-|w|/wc} * 2/(1+e^{-beta_b w}); detailed balance exact."""
    return 2 * np.pi * alpha * np.exp(-abs(w) / wc) * 2.0 / (1.0 + np.exp(-beta_b * w))


def level_sums(c, K, tol=1e-7):
    o = np.argsort(K)
    Ks, cs = K[o], c[o]
    g = [cs[0]]; last = Ks[0]
    for k, v in zip(Ks[1:], cs[1:]):
        if abs(k - last) < tol: g[-1] += v
        else: g.append(v); last = k
    return np.array(g)


def slowest_visible(lam, VL, E, V, d, rel=1e-6):
    """First non-stationary mode whose level-summed H-diagonal is nonzero (what a Gibbs start sees).
    Degenerate eigenvalues: rotate within the eigenspace so that only one combination is visible."""
    k = 1
    while k < len(lam):
        grp = [k]
        while grp[-1] + 1 < len(lam) and abs(lam[grp[-1] + 1] - lam[k]) < 1e-9 * max(1, abs(lam[k])):
            grp.append(grp[-1] + 1)
        Cs = np.array([level_sums(overlap_coeffs(VL[:, j], (E, V), d), E) for j in grp])   # (g, levels)
        nrm = np.linalg.norm(Cs)
        if nrm > rel * np.sqrt(len(grp)):
            # combination with the largest visible part
            u, s, vh = np.linalg.svd(Cs.T, full_matrices=False)
            w = vh[0].conj()
            vec = VL[:, grp] @ w
            return grp[0], vec, len(grp), (s[1] / s[0] if len(s) > 1 else 0.0)
        k = grp[-1] + 1
    return None, None, 0, 0.0
