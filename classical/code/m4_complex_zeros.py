"""M4: Mpemba zeros in the COMPLEX beta plane. a2(beta) = Nm(beta)/Z(beta),
Nm = sum_s g l2 e^{-beta E} (zeros = Mpemba temperatures), Z = sum g e^{-beta E} (Fisher zeros = poles).
Zeros found by cell winding on a grid, refined by Newton."""
import numpy as np, sys, time
from m3_bipartite import build, slow_left


def expsum(beta, w, logw, E):
    """F(beta) = sum w exp(logw - beta E) for complex beta array; returns F scaled by a positive
    per-point factor (phase exact) and the log of that factor."""
    b = np.asarray(beta)[..., None]
    X = logw - b.real * E                              # real part of exponent
    mx = X.max(axis=-1, keepdims=True)
    F = np.sum(w * np.exp(X - mx) * np.exp(-1j * b.imag * E), axis=-1)
    return F, mx[..., 0]


def zeros_in_box(w, logw, E, ure=(-4, 4), uim=(0.0, 2.0), nre=800, nim=200):
    re = np.linspace(*ure, nre); im = np.linspace(*uim, nim)
    B = re[None, :] + 1j * im[:, None]
    F = np.empty(B.shape, complex)
    for k in range(nim):
        F[k], _ = expsum(B[k], w, logw, E)
    ph = np.angle(F)
    d = lambda a, b: np.angle(np.exp(1j * (b - a)))
    wind = (d(ph[:-1, :-1], ph[:-1, 1:]) + d(ph[:-1, 1:], ph[1:, 1:]) +
            d(ph[1:, 1:], ph[1:, :-1]) + d(ph[1:, :-1], ph[:-1, :-1])) / (2 * np.pi)
    ii, jj = np.where(np.abs(wind) > 0.5)
    z0 = 0.5 * (B[ii, jj] + B[ii + 1, jj + 1])
    # Newton refine on the unscaled sum (use exact derivative)
    out = []
    for z in z0:
        for _ in range(30):
            X = logw - z * E; mx = X.real.max()
            t = w * np.exp(X - mx)
            f = t.sum(); fp = -(E * t).sum()
            if fp == 0: break
            dz = f / fp; z = z - dz
            if abs(dz) < 1e-12: break
        out.append(z)
    out = np.array(out)
    if len(out):
        out = out[(out.real > ure[0]) & (out.real < ure[1]) & (out.imag > -1e-9) & (out.imag < uim[1])]
        out = np.unique(np.round(out, 8))
    return out


def model(N, H, Tb):
    E, logg, K = build(N, H, Tb)
    lam, l, lp = slow_left(E, logg, K, Tb)
    if l[np.argmin(E)] < 0: l = -l
    return E, logg, l, lam


def report(N, H, Tb, box=((-4, 4), (0, 2.0))):
    E, logg, l, lam = model(N, H, Tb)
    logw = logg - logg.max()
    zm = zeros_in_box(l, logw, E, *box)
    zf = zeros_in_box(np.ones_like(l), logw, E, *box)
    return zm, zf, lam


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'cut'
    if mode == 'cut':
        H = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
        N = 70
        for Tb in np.round(np.arange(2.40, 3.01, 0.05), 3):
            zm, zf, lam = report(N, H, Tb, ((-3, 3), (-0.05, 1.5)))
            near = sorted(zm, key=lambda z: abs(z.imag))[:5]
            print(f'H={H} Tb={Tb:.2f} beta_b={1/Tb:.3f} | Mpemba zeros (Im<1.5, |Re|<3): ' +
                  ', '.join(f'{z.real:+.3f}{z.imag:+.3f}i' for z in sorted(near, key=lambda z: z.real)) +
                  f' | nearest Fisher zero Im {min([z.imag for z in zf], default=np.nan):.3f}', flush=True)
    elif mode == 'scale':
        H, Tb = float(sys.argv[2]), float(sys.argv[3])
        for N in (20, 30, 50, 70, 100, 140):
            t0 = time.time()
            zm, zf, lam = report(N, H, Tb, ((-3, 3), (-0.05, 1.0)))
            zr = zm[np.abs(zm.imag) < 1e-6]; zc = zm[np.abs(zm.imag) >= 1e-6]
            nearest = min(zc, key=lambda z: z.imag) if len(zc) else None
            fz = min(zf, key=lambda z: z.imag) if len(zf) else None
            print(f'N={N:3d} real Mpemba zeros {np.round(zr.real, 4)}  closest complex {nearest if nearest is None else np.round(nearest, 4)}  '
                  f'#complex(Im<1) {len(zc)}  closest Fisher {fz if fz is None else np.round(fz, 4)}  [{time.time()-t0:.1f}s]', flush=True)
