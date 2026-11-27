"""M3: Klich et al. / Lu-Raz antiferromagnetic Ising on the complete bipartite graph
(PRX 9, 021060): H = (N/2)[x1 x2 - H (x1 + x2)], Glauber single-spin flips, macrostates (n1, n2).
Zeros of a2(beta) over the WHOLE real line: inverse (beta > beta_b), direct (0 < beta < beta_b),
negative T (beta < 0). l2 from inverse iteration on the backward generator (pi spans e^-200)."""
import numpy as np, time, sys
from scipy.special import gammaln
from scipy.sparse import coo_matrix, identity
from scipy.sparse.linalg import splu
from concurrent.futures import ProcessPoolExecutor


def build(N, H, Tb):
    M = N // 2
    n1, n2 = np.meshgrid(np.arange(M + 1), np.arange(M + 1), indexing='ij')
    n1, n2 = n1.ravel(), n2.ravel()
    x1, x2 = (2 * n1 - M) / M, (2 * n2 - M) / M
    E = M * (x1 * x2 - H * (x1 + x2))
    logg = (gammaln(M + 1) - gammaln(n1 + 1) - gammaln(M - n1 + 1)
            + gammaln(M + 1) - gammaln(n2 + 1) - gammaln(M - n2 + 1))
    idx = lambda a, b: a * (M + 1) + b
    rows, cols, vals = [], [], []
    bb = 1.0 / Tb
    for d1, d2 in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        m1, m2 = n1 + d1, n2 + d2
        ok = (m1 >= 0) & (m1 <= M) & (m2 >= 0) & (m2 <= M)
        i = np.where(ok)[0]; j = idx(m1[ok], m2[ok])
        dE = E[j] - E[i]
        # number of spins that can flip: up-flip uses # down spins, down-flip uses # up spins
        cnt = np.where(d1 == 1, M - n1[i], np.where(d1 == -1, n1[i], np.where(d2 == 1, M - n2[i], n2[i])))
        rate = cnt / (1.0 + np.exp(np.clip(bb * dE, -700, 700)))
        rows.append(i); cols.append(j); vals.append(rate)
    rows = np.concatenate(rows); cols = np.concatenate(cols); vals = np.concatenate(vals)
    n = (M + 1) ** 2
    # exact lumping onto sublattice-swap classes {n1, n2}: Gibbs starts are swap-symmetric, so
    # antisymmetric modes (staggered magnetisation) have a2 == 0 identically and must be excluded
    a, b = np.minimum(n1, n2), np.maximum(n1, n2)
    key = a * (M + 1) + b
    uniq, cls = np.unique(key, return_inverse=True)
    rep = n1 <= n2
    keep = rep[rows]
    nc = len(uniq)
    K = coo_matrix((vals[keep], (cls[rows[keep]], cls[cols[keep]])), shape=(nc, nc)).tocsr()
    K.setdiag(0); K.eliminate_zeros()
    Ec = np.zeros(nc); lg = np.zeros(nc)
    Ec[cls[rep]] = E[rep]; lg[cls[rep]] = logg[rep] + np.where(n1[rep] < n2[rep], np.log(2.0), 0.0)
    return Ec, lg, K


def slow_left(E, logg, K, Tb, nmodes=3):
    """eigenvalues from symmetrized dense matrix; l2 from inverse iteration on backward generator."""
    n = len(E)
    out = np.asarray(K.sum(axis=1)).ravel()
    G = K - coo_matrix((out, (np.arange(n), np.arange(n))), shape=(n, n)).tocsr()  # backward generator
    lp = logg - E / Tb; lp -= lp.max()
    # symmetrize: S_ij = sqrt(pi_i/pi_j) G_ij  (G_ij = rate i->j)   (pi_i G_ij = pi_j G_ji)
    Gd = G.toarray()
    s = np.exp(0.5 * lp)
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        S = np.exp(0.5 * (lp[:, None] - lp[None, :])) * Gd
    S[~np.isfinite(S)] = 0
    S = 0.5 * (S + S.T)
    lam = np.linalg.eigvalsh(S)[::-1][:nmodes]
    mu = lam[1] * (1 + 1e-7) if lam[1] != 0 else -1e-12
    lu = splu((G - mu * identity(n, format='csr')).tocsc())
    l = np.ones(n)
    for _ in range(4):
        l = lu.solve(l); l /= np.abs(l).max()
    return lam, l, lp


def logN(l, logg, E, betas):
    """N(beta) = sum g l e^{-beta E} (sign and scaled magnitude), overflow-safe."""
    X = logg[None, :] - np.outer(betas, E)
    mx = X.max(axis=1, keepdims=True)
    return (np.exp(X - mx) @ l)


BETAS = np.concatenate([-np.logspace(1.5, -4, 1200), np.logspace(-4, 1.5, 1200)])


def energy_levels(E, w, tol=1e-7):
    o = np.argsort(E); Es, ws = E[o], w[o]
    br = np.concatenate([[True], np.diff(Es) > tol])
    gid = np.cumsum(br) - 1
    c = np.bincount(gid, weights=ws)
    return Es[br], c


def analyse(args):
    N, H, Tb = args
    E, logg, K = build(N, H, Tb)
    lam, l, lp = slow_left(E, logg, K, Tb)
    if l[np.argmin(E)] < 0: l = -l
    bb = 1 / Tb
    f = logN(l, logg, E, BETAS)
    sg = np.sign(f)
    i = np.where(sg[1:] * sg[:-1] < 0)[0]
    z = 0.5 * (BETAS[i] + BETAS[i + 1])
    j = np.argmin(np.abs(z - bb)) if len(z) else None
    trivial_ok = len(z) and abs(z[j] - bb) < 0.05 * bb
    if trivial_ok: z = np.delete(z, j)
    neg = int(np.sum(z < 0)); dirp = int(np.sum((z > 0) & (z < bb))); inv = int(np.sum(z > bb))
    # Descartes on energy-resolved coefficients (weights g * l, but signs need care: scale by max)
    Elev, c = energy_levels(E, l * np.exp(logg - logg.max()))
    # top/ground signs (level sums)
    s_top, s_gnd = np.sign(c[-1]), np.sign(c[0])
    s_inf = np.sign(np.sum(l * np.exp(logg - logg.max())))
    zneg = z[z < 0]
    return (H, Tb, neg, dirp, inv, int(s_top != s_inf), int(s_top != s_gnd), int(trivial_ok),
            (zneg.max() if len(zneg) else np.nan), lam[1], lam[2])


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 70
    t0 = time.time(); r = analyse((N, 0.5, 1.0)); print('bench', round(time.time() - t0, 2), 's', r, flush=True)
    Hs = np.round(np.linspace(0.0, 2.5, 26), 3); Ts = np.round(np.linspace(0.1, 3.0, 30), 3)
    grid = [(N, h, t) for h in Hs for t in Ts]
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:
        R = np.array(list(ex.map(analyse, grid, chunksize=4)))
    np.save(f'results/m3_grid_N{N}.npy', R)
    H, Tb, neg, dirp, inv, forced, whole_par, triv = R[:, 0], R[:, 1], R[:, 2], R[:, 3], R[:, 4], R[:, 5], R[:, 6], R[:, 7]
    tot = neg + dirp + inv
    print(f'N={N}: {len(R)} pts in {time.time()-t0:.1f}s; trivial zero found {triv.mean():.3f}')
    print('forced rule (odd #neg <=> sign top != sign T=inf):', np.mean((neg % 2) == forced))
    print('whole-line parity (odd #all <=> sign top != sign ground):', np.mean(((tot + 1) % 2) == whole_par))
    white = (dirp == 0) & (inv == 0)
    print(f'P(direct strong) {np.mean(dirp>0):.3f}  P(inverse strong) {np.mean(inv>0):.3f}  P(neg-T strong) {np.mean(neg>0):.3f}')
    print(f'no positive-T strong effect: {white.sum()} pts, of which neg-T strong: {np.mean(neg[white]>0):.3f}')
    # ascii map: rows = Tb (top = high), cols = H
    print('\nmap (rows Tb high->low, cols H 0->2.5): code = neg/dir/inv  (. none, N neg only, D dir, I inv, combos)')
    for t in Ts[::-1]:
        row = ''
        for h in Hs:
            k = np.where((H == h) & (Tb == t))[0][0]
            c = ('N' if neg[k] else '') + ('D' if dirp[k] else '') + ('I' if inv[k] else '')
            row += {'': '.', 'N': 'N', 'D': 'D', 'I': 'I', 'ND': 'B', 'NI': 'J', 'DI': 'X', 'NDI': '*'}[c]
        print(f'{t:4.1f} {row}')


if __name__ == '__main__':
    main()
