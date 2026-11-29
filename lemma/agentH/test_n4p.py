import numpy as np, sys, itertools, time
from loc3 import *
n = 4
R = Relax(n, verbose=False)
objp = np.zeros(R.norb)
for r in range(n + 1):
    for K in itertools.combinations(range(n), r):
        cf = (-0.5) ** (n - r) / 2
        objp[R.orbit_of([A_in if s in K else ID for s in range(n)])] += cf
        objp[R.orbit_of([B_in if s in K else ID for s in range(n)])] += cf
base = solve(R, obj=objp)
print('Q+_4 iso, plain 3-rep:', base.status, base.obj_val, base.obj_val_dual)
thetas = np.linspace(0, np.pi/4, 9)
psd = []
for th in thetas:
    Bt = site_matrix_betas(cnorm(th))
    for sign in (-1, 1):
        psd.append(herm_to_real(loc_functional(R, Bt, sign)))
for lab, ex_psd, ex_lin in [('slices', psd, []), ('slices+Q4', psd, [R.obj]), ('Q4 only', [], [R.obj])]:
    s = solve(R, obj=objp, extra_psd=ex_psd, extra_lin=ex_lin)
    print(lab, s.status, s.obj_val, s.obj_val_dual)
