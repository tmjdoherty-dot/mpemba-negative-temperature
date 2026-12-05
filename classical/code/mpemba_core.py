"""Core tools: detailed-balance Markov chains, slow mode, overlap a2(beta) over the
whole real beta line (beta < 0 = negative temperature), zero counting, Descartes bound."""
import numpy as np


def generator_from_barriers(E, B, beta_b, adj=None):
    """Arrhenius rates i->j = exp(-beta_b (B_ij - E_i)); B symmetric, B_ij >= max(E_i, E_j).
    Returns R with R[j, i] = rate i->j, columns summing to 0."""
    n = len(E)
    K = np.exp(-beta_b * (B - E[:, None]))      # K[i, j] = rate i->j
    if adj is not None:
        K = K * adj
    np.fill_diagonal(K, 0.0)
    R = K.T.copy()
    R[np.diag_indices(n)] = -K.sum(axis=1)
    return R


def slow_modes(R, E, beta_b, k=3):
    """Symmetrize with pi; return eigenvalues (descending, 0 first) and left eigvecs l_n
    normalised so sum_x l_n(x) r_n(x) = 1 (r_n = pi * l_n)."""
    w = -beta_b * E
    w = w - w.max()
    pi = np.exp(w); pi /= pi.sum()
    s = np.sqrt(pi)
    S = (R * s[None, :]) / s[:, None]           # Pi^{-1/2} R Pi^{1/2}
    S = 0.5 * (S + S.T)
    lam, V = np.linalg.eigh(S)
    order = np.argsort(-lam)
    lam, V = lam[order], V[:, order]
    L = V / s[:, None]                          # left eigvecs, sum l r = sum v^2 = 1
    return lam[:k], L[:, :k], pi


def numer_sign_grid(l, E, betas):
    """sign of N(beta) = sum_x l(x) exp(-beta E_x), overflow-safe."""
    X = -np.outer(betas, E)                     # (nb, n)
    X = X - X.max(axis=1, keepdims=True)
    return np.exp(X) @ l


def a2_of_beta(l, E, betas):
    X = -np.outer(betas, E)
    X = X - X.max(axis=1, keepdims=True)
    P = np.exp(X)
    return (P @ l) / P.sum(axis=1)


def energy_resolved(l, E, tol=1e-9):
    """c_E = sum of l over states with energy E (sorted ascending)."""
    order = np.argsort(E)
    Es, ls = E[order], l[order]
    groups_E, groups_c = [Es[0]], [ls[0]]
    for e, v in zip(Es[1:], ls[1:]):
        if abs(e - groups_E[-1]) < tol:
            groups_c[-1] += v
        else:
            groups_E.append(e); groups_c.append(v)
    return np.array(groups_E), np.array(groups_c)


def sign_changes(c, rel=1e-12):
    c = c[np.abs(c) > rel * np.abs(c).max()]
    s = np.sign(c)
    return int(np.sum(s[1:] != s[:-1]))


def real_zeros(l, E, beta_b, bmax=None, nb=40001):
    """Locate sign changes of N(beta) on a grid; drop the trivial zero at beta_b.
    Returns array of nontrivial zero locations (approx)."""
    if bmax is None:
        dE = np.diff(np.unique(np.round(E, 12)))
        bmax = 60.0 / max(dE.min(), 1e-6) if len(dE) else 50.0
        bmax = min(bmax, 2000.0)
    # grid dense near 0 and beta_b, sinh-spaced to reach large |beta|
    u = np.linspace(-1, 1, nb)
    betas = np.sinh(u * np.arcsinh(bmax / 0.05)) * 0.05
    betas = np.unique(np.concatenate([betas, beta_b + np.linspace(-1e-3, 1e-3, 5) * max(1, abs(beta_b))]))
    f = numer_sign_grid(l, E, betas)
    sg = np.sign(f)
    idx = np.where(sg[1:] * sg[:-1] < 0)[0]
    z = 0.5 * (betas[idx] + betas[idx + 1])
    # remove the trivial zero (closest to beta_b)
    if len(z):
        j = np.argmin(np.abs(z - beta_b))
        if abs(z[j] - beta_b) < 1e-2 * max(1, abs(beta_b)):
            z = np.delete(z, j)
    return z
