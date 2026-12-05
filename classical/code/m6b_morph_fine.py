"""M6b: fine walls->tails morph (S-B potential, F = 25, shallow wall at join + 0.3, deep wall at
join + D). Track real zeros on the whole beta line, extrema, and the nearest complex zeros of a2."""
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from m6_linear_tails import potential, slow_mode, a2, f
from m4_complex_zeros import zeros_in_box

F = 25.0
BET = np.concatenate([-np.logspace(2.5, -3, 2500), np.logspace(-3, np.log10(0.98), 2500)])
x0 = np.linspace(-5, 5, 10001); _, XL, XR = potential(x0, f * F, F)


def run(D):
    dx = 0.002
    x = np.arange(XL - D, XR + 0.3 + dx / 2, dx)
    V, _, _ = potential(x, f * F, F)
    lam, l = slow_mode(x, V)
    a = a2(l, V, BET, dx)
    s = np.sign(a); i = np.where(s[1:] * s[:-1] < 0)[0]
    z = 0.5 * (BET[i] + BET[i + 1]); z = z[np.abs(z - 1.0) > 0.02]
    da = np.diff(a); j = np.where(np.sign(da[1:]) != np.sign(da[:-1]))[0] + 1
    ext = BET[j]
    # complex zeros of the numerator (downsample states 4x for speed; weights = l * dx)
    zc = zeros_in_box(l[::4], np.zeros(len(l[::4])), V[::4], (-1.5, 1.2), (-0.05, 1.5), nre=500, nim=300)
    zc = zc[zc.imag > 1e-6]
    near = sorted(zc, key=lambda q: abs(q.imag))[:3]
    top = 'deep' if V[0] > V[-1] else 'shallow'
    return D, z, ext, near, top, V[0] - V[-1]


if __name__ == '__main__':
    Ds = np.round(np.concatenate([np.arange(1.0, 3.01, 0.1), [4, 6, 10]]), 3)
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:
        out = list(ex.map(run, Ds))
    for D, z, ext, near, top, dv in out:
        print(f'D={D:5.2f} top={top:7s} (Vdeep-Vshallow {dv:+6.2f}) | real zeros beta: ' +
              (', '.join(f'{b:+.4f}(T={1/b:+.2f})' for b in z) or '-') +
              ' | extrema T: ' + (', '.join(f'{1/b:+.2f}' for b in ext) or '-') +
              ' | nearest complex zeros: ' + ', '.join(f'{q.real:+.3f}{q.imag:+.3f}i' for q in near), flush=True)
    print(f'{time.time()-t0:.0f}s')
