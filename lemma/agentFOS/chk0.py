import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentT23')
import numpy as np
import lib as T
from fos import *
rng = np.random.default_rng(1)
err = 0; errD = 0
for _ in range(20):
    U = rand_frame(rng); V = rand_frame(rng)
    g1 = gvals(U, V); g2 = T.sectors_np(U, V, 3, 2)
    err = max(err, max(abs(g1[j] - g2[(j,)]) for j in range(3)))
    BK, _ = T.budgets_np(U, V, 3, 2); DU, XU = comps(psi_from(U)); DV, XV = comps(psi_from(V))
    errD = max(errD, max(abs(BK[(j,)] - DU[j] * DV[j]) for j in range(3)), abs(BK[(0, 1, 2)] - XU * XV))
print('g err', err, 'D err', errD)
for name, (U, V) in families().items():
    U = orth(U); V = orth(V)
    e, g, DU, DV, XU, XV = excess(U, V)
    print(f'{name:9s} exc {e:+.6f} g {np.round(g,4)} DUDV {np.round(DU*DV,4)} X {XU*XV:.4f}')
