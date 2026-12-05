"""Core for the 'forbidden at T > 0, open at T < 0' question.
Ising spin systems in the Ohga-Hayakawa-Ito class (J >= 0, h_i >= sum_j J_ij, attractive single-flip rates),
generic detailed-balance generators, overlap a2(beta) on the whole real beta line, and finite-time mean energy."""
import numpy as np

PHI = {
    "glauber": lambda x: 1.0 / (1.0 + np.exp(np.clip(x, -700, 700))),
    "metro": lambda x: np.minimum(1.0, np.exp(-np.clip(x, -700, 700))),
    "sym": lambda x: np.exp(-0.5 * np.clip(x, -1400, 1400)),
}


def ising_states(N):
    b = (np.arange(2 ** N)[:, None] >> np.arange(N)[None, :]) & 1
    return 2 * b - 1                                  # sigma, shape (2^N, N); bit i = spin i up


def ising_energy(S, J, h):
    return -0.5 * np.einsum("si,ij,sj->s", S, J, S) - S @ h


def ising_generator(J, h, Gam, beta_b, phi="glauber"):
    """Single-spin-flip rates Gam_i * phi(beta_b dE). Returns (R, E, S) with R[j, i] = rate i -> j."""
    N = len(h)
    S = ising_states(N)
    E = ising_energy(S, J, h)
    n = 2 ** N
    R = np.zeros((n, n))
    idx = np.arange(n)
    f = PHI[phi]
    for i in range(N):
        j = idx ^ (1 << i)
        dE = E[j] - E
        R[j, idx] += Gam[i] * f(beta_b * dE)
    R[idx, idx] = -R.sum(axis=0)
    return R, E, S


def gibbs(E, beta):
    w = -beta * E
    w = w - w.max()
    p = np.exp(w)
    return p / p.sum()


def spectrum(R, E, beta_b):
    """Full spectrum of a detailed-balance generator. Returns lam (0 first, descending), L (left eigvecs,
    columns), Rr (right eigvecs = pi * L), pi. Normalised sum_x L_n R_n = 1."""
    pi = gibbs(E, beta_b)
    s = np.sqrt(pi)
    Sm = (R * s[None, :]) / s[:, None]
    Sm = 0.5 * (Sm + Sm.T)
    lam, V = np.linalg.eigh(Sm)
    o = np.argsort(-lam)
    lam, V = lam[o], V[:, o]
    return lam, V / s[:, None], V * s[:, None], pi


def a_of_beta(l, E, betas):
    X = -np.outer(betas, E)
    X = X - X.max(axis=1, keepdims=True)
    P = np.exp(X)
    return (P @ l) / P.sum(axis=1)


def beta_grid(beta_b, W, nb=6001, bmax_W=200.0):
    """Sinh-spaced grid on [-bmax, bmax] (dense near 0), plus points near beta_b; in units of 1/W."""
    bmax = bmax_W / W
    u = np.linspace(-1, 1, nb)
    g = np.sinh(u * np.arcsinh(bmax / (0.01 / W))) * (0.01 / W)
    return np.unique(np.concatenate([g, [0.0, beta_b]]))


def slowest_visible(lam, L, E, tol=1e-10):
    """Index of the slowest nonzero mode whose level sums sum_{E_x = E_k} l(x) are not all ~0
    (invisible modes, e.g. from symmetry, are skipped). Returns (index, degenerate_flag)."""
    Er = np.round(E, 9)
    levels, inv = np.unique(Er, return_inverse=True)
    for n in range(1, len(lam)):
        c = np.bincount(inv, weights=L[:, n], minlength=len(levels))
        if np.abs(c).max() > tol * np.abs(L[:, n]).max():
            degen = abs(lam[n] - lam[n + 1]) < 1e-9 * abs(lam[n]) if n + 1 < len(lam) else False
            degen = degen or abs(lam[n] - lam[n - 1]) < 1e-9 * abs(lam[n])
            return n, degen
    return None, False


def classify(a, betas, beta_b, rel=1e-3):
    """Return dict: monotone on (0, beta_b]? zeros (beta != beta_b) list; weak hot-side effect on beta > 0 only
    and on the whole hot side (Lu-Raz: some hotter start with |a| smaller by >= rel * max|a| hot side)."""
    out = {}
    hot = betas < beta_b * (1 - 1e-9)
    # zeros of a excluding beta_b
    ib = int(np.argmin(np.abs(betas - beta_b)))
    aa_ = a.copy()
    aa_[ib] = 0.5 * (a[ib - 1] + a[ib + 1]) if 0 < ib < len(a) - 1 else a[ib]   # drop the exact trivial zero
    sg = np.sign(aa_)
    k = np.where(sg[1:] * sg[:-1] < 0)[0]
    k = k[(k != ib - 1) & (k != ib)]                   # the trivial zero's own interval
    z = 0.5 * (betas[k] + betas[k + 1])
    out["zeros"] = z
    out["zeros_pos"] = z[(z > 0) & (z < beta_b)]
    out["zeros_cold"] = z[z > beta_b]
    out["zeros_neg"] = z[(z < 0)]

    def weak(mask):
        b, x = betas[mask], np.abs(a[mask])          # increasing beta
        if len(x) < 3:
            return False, None
        # running min of |a| over hotter starts (smaller beta), compare with |a| at beta_c
        runmin = np.minimum.accumulate(x)            # min over b' <= b
        gap = x - runmin
        scale = x.max()
        j = np.argmax(gap)
        if gap[j] > rel * scale:
            return True, b[j]
        return False, None
    pos = hot & (betas > 0)
    out["weak_pos"], out["Tc_pos"] = weak(pos)
    out["weak_all"], out["bc_all"] = weak(hot)
    # monotone on (0, beta_b): da sign changes
    bb, aa = betas[pos], a[pos]
    d = np.diff(aa)
    sc = np.abs(aa).max() * 1e-9
    d = d[np.abs(d) > sc]
    out["mono_pos"] = bool(np.all(d > 0) or np.all(d < 0))
    return out


def monotone_in_order(l, N, tol=1e-9):
    """Is l monotone in the componentwise order on {0,1}^N? +1 increasing, -1 decreasing, 0 neither."""
    idx = np.arange(2 ** N)
    diffs = []
    for i in range(N):
        lo = idx[(idx >> i) & 1 == 0]
        diffs.append(l[lo | (1 << i)] - l[lo])
    d = np.concatenate(diffs)
    sc = tol * np.abs(l).max()
    if np.all(d >= -sc):
        return 1
    if np.all(d <= sc):
        return -1
    return 0


def mean_energy_curves(lam, L, Rr, E, betas, ts):
    """<E>_t - E_eq for Gibbs starts at each beta: array (len(betas), len(ts))."""
    X = -np.outer(betas, E)
    X = X - X.max(axis=1, keepdims=True)
    P = np.exp(X); P /= P.sum(axis=1, keepdims=True)
    A = P @ L                                         # a_n(beta)
    B = E @ Rr                                        # <E, r_n>
    A[:, 0] = 0.0
    return (A * B[None, :]) @ np.exp(np.outer(lam, ts))


def slow_left_sparse(R, k=3):
    """Slow left eigenvectors from the backward generator G = R^T (functions on states, O(1) everywhere), by sparse
    shift-invert. Avoids l = v / sqrt(pi), which loses all precision where pi is tiny (cold baths, high-energy states).
    Returns eigenvalues (descending: 0, lambda2, ...) and left eigenvectors as columns (real parts)."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import eigs
    G = sp.csr_matrix(R.T)
    scale = abs(G.diagonal()).max()
    vals, vecs = eigs(G, k=k, sigma=1e-9 * scale, which="LM", tol=1e-13, maxiter=100000)
    o = np.argsort(-vals.real)
    vals, vecs = vals[o].real, vecs[:, o].real
    vecs = vecs / np.abs(vecs).max(axis=0, keepdims=True)
    return vals, vecs
