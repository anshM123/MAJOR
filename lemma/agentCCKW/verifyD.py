import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from lib import T, compress, planes, lhs
from roof import roof
from tlib import lam
for fn in sys.argv[1:]:
    rho = np.load(fn); d = 3
    V = T(rho, d) - min(roof(rho, d, K=K, starts=6, rng=np.random.default_rng(K))[0] for K in (9, 12))
    D = 0; B = 0
    for p in planes(d):
        l = lam(torch.tensor(compress(rho, d, p))).numpy(); D += max(0, l[0]**2 - (l[1:]**2).sum()); B += l[0]**2
    print(fn, f'V(T-R_found)= {V:.5f}  sum lam1^2 {B:.5f}  sum(lam1^2-rest)_+ {D:.5f}  sumC2 {lhs(rho, d):.5f}')
