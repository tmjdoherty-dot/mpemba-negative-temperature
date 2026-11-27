"""Two dipolar-coupled spin-1/2 (Solomon populations), Zeeman H = -w(s1+s2)/2 (+ optional J s1 s2,
+ optional heteronuclear offset). Rates W0 (zero-quantum 01<->10), W1 (single), W2 (double 00<->11),
detailed balance at beta_b via exp(-beta_b dE/2). Gibbs family over the whole beta line:
where are the zeros of a2(beta) for the slowest mode, and of the slowest VISIBLE mode?"""
import numpy as np, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'code'))  # ../../code/mpemba_core.py
from mpemba_core import slow_modes, real_zeros, a2_of_beta

# states: 0=uu,1=ud,2=du,3=dd ; s=+1 for u
S = np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
def energies(w1, w2, J):
    return -0.5*(w1*S[:,0] + w2*S[:,1]) + J*S[:,0]*S[:,1]

def generator(E, beta_b, W0, W1, W2):
    n = 4; K = np.zeros((n,n))
    pairs = {(0,1):W1,(0,2):W1,(1,3):W1,(2,3):W1,(0,3):W2,(1,2):W0}
    for (i,j),w in pairs.items():
        K[i,j] = w*np.exp(-beta_b*(E[j]-E[i])/2); K[j,i] = w*np.exp(-beta_b*(E[i]-E[j])/2)
    R = K.T.copy(); R[np.diag_indices(n)] = -K.sum(axis=1); return R

W0, W1, W2 = 2.0, 3.0, 12.0   # extreme narrowing ratios (K0/24 units)
for (w1,w2,J,lab) in [(1,1,0,'homonuclear, J=0'),(1,1.0,0.05,'homo, J=0.05'),(1,0.25,0,'hetero w2/w1=0.25 (1H-13C)'),(1,1.02,0,'homo + 2% shift')]:
    E = energies(w1,w2,J)
    print(f'\n== {lab}: E={E}')
    for bb in [0.1, 0.5, 1.0, 2.0, 4.0]:
        R = generator(E, bb, W0, W1, W2)
        lam, L, pi = slow_modes(R, E, bb, k=4)
        out = []
        for m in (1,2,3):
            l = L[:,m]
            z = real_zeros(l, E, bb, bmax=200)
            a0 = a2_of_beta(l, E, np.array([-bb]))[0]
            amax = np.abs(a2_of_beta(l,E,np.linspace(-20,20,2001))).max()
            out.append(f'mode{m} lam={lam[m]:.3f} zeros={np.round(z,4)} |a(-bb)|/max={abs(a0)/amax:.1e}')
        print(f' bb*w={bb}:'); [print('   ',o) for o in out]
