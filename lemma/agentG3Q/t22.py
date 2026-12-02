import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dualcert import *
import lib
n = 3; B = basis(n); VB = Vbasis(n); rng = np.random.default_rng(1)
from linlib import product_psi
def tops(Psi):
    xs = {}
    for S in subsets(n):
        Bs = B[S].numpy(); M = Bs.T @ Psi @ Bs; Uu, sv, Vh = np.linalg.svd(M)
        x = Vh[0].conj(); val = x @ M @ x; xs[S] = x * np.exp(-1j*np.angle(val)/2)
    return xs
t0 = time.time()
xs = {}
for S in subsets(n):
    d = B[S].shape[1]; x = rng.standard_normal(d) + 1j*rng.standard_normal(d); xs[S] = x/np.linalg.norm(x)
print('n=3 random x-tuple: t* =', solve(xs, n, B, VB), f'{time.time()-t0:.0f}s', flush=True)
for nm in ['GHZ', 'F1']:
    U, V = lib.fam(nm); U, V = lib.lu(U, V, rng); Psi = product_psi(U, V).numpy()
    print(nm, 'tight x-tuple: t* =', solve(tops(Psi), n, B, VB), flush=True)
