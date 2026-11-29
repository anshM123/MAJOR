import numpy as np, sys, itertools
from rep2 import *
n = int(sys.argv[1])
R = Relax2(n)
print('base', solve_lp(R).fun)
I3 = np.eye(3)
def Pw(th, phi=0.0):
    w = np.array([np.cos(th), 1j*np.sin(th), 0]); w = w/np.linalg.norm(w)
    return I3 - np.outer(w, w.conj())
cuts = []
for th in np.linspace(0, np.pi/4, 9):
    for nthin in range(1, n+1):
        mats = [I3]*(n-nthin) + [Pw(th)]*nthin
        K = F2(mats, None); Kb = F2(mats, None, conj=True)
        for sign in (-1, 1):
            cuts.append(q_loc_row(R, [(1.0, K, K), (float(sign), Kb, Kb)]))
res = solve_lp(R, extra=cuts)
print('with thin-copy localizers (P_w on 1..n sites, both signs):', res.fun)
Lf = R.full(res.x)
