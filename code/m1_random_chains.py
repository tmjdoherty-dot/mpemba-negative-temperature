"""M1: random detailed-balance chains. Where do the zeros of a2(beta) sit on the WHOLE
real beta line (cold side beta > beta_b, hot positive 0 < beta < beta_b, negative T beta < 0)?
Checks: Descartes/Laguerre bound (#nontrivial real zeros <= S-1, same parity), and the
forced-negative-T rule sign(l2(top)) != sign(sum l2)  =>  odd # zeros at beta < 0."""
import numpy as np, time, sys
from concurrent.futures import ProcessPoolExecutor
from mpemba_core import generator_from_barriers, slow_modes, energy_resolved, sign_changes, real_zeros


def one_batch(args):
    seed, n, nchain, beta_b, graph = args
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(nchain):
        E = rng.uniform(0, 1, n)
        Bx = rng.uniform(0, 1, (n, n)); Bx = 0.5 * (Bx + Bx.T)
        B = np.maximum.outer(E, E) + Bx
        adj = None
        if graph == 'sparse':
            # random connected graph: ring + extra edges with prob 3/n
            adj = (rng.uniform(size=(n, n)) < 3.0 / n).astype(float)
            adj = np.triu(adj, 1); adj = adj + adj.T
            perm = rng.permutation(n)
            for a, b in zip(perm, np.roll(perm, 1)):
                adj[a, b] = adj[b, a] = 1.0
        R = generator_from_barriers(E, B, beta_b, adj)
        lam, L, pi = slow_modes(R, E, beta_b, k=3)
        if abs(lam[1] - lam[2]) < 1e-10 * abs(lam[1]):
            continue  # degenerate slow mode: skip
        l = L[:, 1]
        Eg, c = energy_resolved(l, E)
        S = sign_changes(c)
        z = real_zeros(l, E, beta_b)
        top = np.sign(l[np.argmax(E)]); tot = np.sign(l.sum()); gnd = np.sign(l[np.argmin(E)])
        out.append((S, len(z), np.sum(z > beta_b), np.sum((z > 0) & (z < beta_b)), np.sum(z < 0),
                    int(top != tot), int(tot != np.sign(l.sum()) if False else 0)))
    return out


def main():
    beta_b = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    configs = [(n, g) for n in (4, 6, 10, 20) for g in ('full', 'sparse')]
    nchain, nbatch = 1000, 12
    with ProcessPoolExecutor(12) as ex:
        for n, g in configs:
            t0 = time.time()
            res = []
            for r in ex.map(one_batch, [(1000 * n + b + (7 if g == 'sparse' else 0) * 100000, n, nchain, beta_b, g) for b in range(nbatch)]):
                res += r
            A = np.array(res)
            S, nz, cold, hotp, neg, forced = A[:, 0], A[:, 1], A[:, 2], A[:, 3], A[:, 4], A[:, 5]
            bound_ok = np.mean(nz <= S - 1); parity_ok = np.mean((nz % 2) == ((S - 1) % 2))
            forced_ok = np.mean((neg % 2) == forced)
            has_neg, has_hotp, has_cold = neg > 0, hotp > 0, cold > 0
            hidden = has_neg & ~has_hotp
            print(f"n={n:2d} {g:6s} N={len(A)}  bound {bound_ok:.4f} parity {parity_ok:.4f} forced-rule {forced_ok:.4f} | "
                  f"P(cold zero) {has_cold.mean():.3f}  P(hot+ zero) {has_hotp.mean():.3f}  P(neg-T zero) {has_neg.mean():.3f}  "
                  f"P(neg & no hot+) {hidden.mean():.3f}  P(forced) {forced.mean():.3f}  "
                  f"mean S {S.mean():.2f}  [{time.time()-t0:.1f}s]", flush=True)


if __name__ == '__main__':
    main()
