import numpy as np, sys, itertools, time, pickle
from loc3 import *
n = 5
t0 = time.time()
R = Relax(n, verbose=True)
print('built', time.time()-t0, flush=True)
thetas = np.linspace(0, np.pi/4, 5)
psd = []
for th in thetas:
    Bt = site_matrix_betas(cnorm(th))
    for sign in (-1, 1):
        psd.append(herm_to_real(loc_functional(R, Bt, sign)))
print('loc built', time.time()-t0, flush=True)
s = solve(R, extra_psd=psd)
print('Q_5 with EP_4 slice localizers:', s.status, s.obj_val, s.obj_val_dual, time.time()-t0, flush=True)
x = np.array(s.x)
np.save('n5_slices_x.npy', x)
for i, M in enumerate(psd):
    print(i, np.linalg.eigvalsh(np.einsum('abo,o->ab', M, x)).min())
