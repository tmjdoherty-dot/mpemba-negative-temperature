"""M4b: do Mpemba zeros and Fisher zeros sit on the same curve near the pinch, and interlace?"""
import numpy as np, sys
from m4_complex_zeros import model, zeros_in_box
H, Tb = 0.5, 2.6
for N in (70, 100, 140):
    E, logg, l, lam = model(N, H, Tb)
    lw = logg - logg.max()
    box = ((0.7, 2.2), (-0.05, 1.3))
    zm = zeros_in_box(l, lw, E, *box, nre=1200, nim=400)
    zf = zeros_in_box(np.ones_like(l), lw, E, *box, nre=1200, nim=400)
    zm = zm[zm.imag > 1e-6]; zf = zf[zf.imag > 1e-6]
    allz = sorted([(z.imag, z.real, 'F') for z in zf] + [(z.imag, z.real, 'M') for z in zm])
    print(f'N={N}: {len(zf)} Fisher, {len(zm)} Mpemba zeros in box; order by Im: ' + ''.join(t for _, _, t in allz))
    for im, re, t in allz[:12]:
        print(f'   {t} {re:+.4f} {im:+.4f}i')
