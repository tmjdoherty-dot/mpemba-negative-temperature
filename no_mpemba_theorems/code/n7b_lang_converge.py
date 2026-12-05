"""N7b: grid convergence of the Langevin edge model at fixed beta (|beta| W up to 3000), n = 30, 45, 60, 80."""
import numpy as np, sys
from multiprocessing import Pool
from nc_core import spectrum, a_of_beta
from n2_langevin2d import grid_generator, monotone_2d
BW = np.array([0.0, -1, -2, -5, -10, -20, -50, -100, -300, -1000, -3000])
def one(args):
    n, ratio, d2, bbw = args
    r = (np.arange(n) + .5) / n; yt = r[-1]; X, Y = np.meshgrid(r, r, indexing="ij")
    phi = 1 - (1 - Y**2 / yt**2) ** 2
    V = X**2 + 2 * (1 + d2) * Y**2 - X**2 * phi
    W = V.max() - V.min(); bb = bbw / W
    Rg = grid_generator(V, ratio, 1.0, 1 / n, bb); E = V.ravel()
    lam, L, Rr, pi = spectrum(Rg, E, bb); l = L[:, 1] * (monotone_2d(L[:, 1], V.shape) or 1)
    fine = -np.geomspace(0.01, 3000, 4000)[::-1] / W
    af = np.abs(a_of_beta(l, E, fine)); a0 = abs(a_of_beta(l, E, np.array([0.0]))[0])
    j = np.argmax(af[fine * W > -300])            # turn within |beta| W <= 300
    return n, ratio, d2, bbw, np.abs(a_of_beta(l, E, BW / W)) / a0, fine[j] * W, af[j] / a0, lam[1] / lam[2]
if __name__ == "__main__":
  jobs = [(n, 1e-3, d2, 1.0) for n in [30, 45, 60, 80] for d2 in [0.0, 3.0]]
  with Pool(8) as p:
    res = p.map(one, jobs)
  print("|a2(beta)| / |a2(T=inf)| at beta W =", BW[1:].astype(int).tolist())
  for n, ratio, d2, bbw, v, bc, pk, gr in res:
    print(f"n={n:3d} d2={d2}: turn at beta_c W = {bc:7.2f}, peak {pk:.4f};  " + " ".join(f"{x:.3f}" for x in v[1:]))
