import numpy as np, sys, itertools, time
from loc3 import *
from genloc import full_L
from cutsearch import search, value, Params
n = 4
R = Relax(n, verbose=False)
objp = np.zeros(R.norb)
for r in range(n + 1):
    for K in itertools.combinations(range(n), r):
        cf = (-0.5) ** (n - r) / 2
        objp[R.orbit_of([A_in if s in K else ID for s in range(n)])] += cf
        objp[R.orbit_of([B_in if s in K else ID for s in range(n)])] += cf
s = solve(R, obj=objp); x = np.array(s.x); print('Q+4 base', s.obj_val)
np.save('n4p_x.npy', x)
Lf = full_L(R, x)
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
t0 = time.time(); P = Params(3, rng); print('eval', value(Lf, P, -1), time.time()-t0)
for trial in range(3):
    for sign in (-1, 1):
        v, P = search(Lf, 3, sign, rng, sweeps=5, verbose=False)
        print('trial', trial, 'sign', sign, 'min value', v, '%.0fs' % (time.time()-t0), flush=True)
