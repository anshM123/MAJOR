import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dualcert import *
n = 2; B = basis(n); VB = Vbasis(n); pts = np.load('n2_tight.npy')
for Psi in pts[:2]:
    xs = {}
    for S in subsets(n):
        Bs = B[S].numpy(); M = Bs.T @ Psi @ Bs; Uu, sv, Vh = np.linalg.svd(M)
        x = Vh[0].conj(); val = x @ M @ x; x = x * np.exp(-1j*np.angle(val)/2); xs[S] = x
    print('tight point: optimal t =', solve(xs, n, B, VB), flush=True)
