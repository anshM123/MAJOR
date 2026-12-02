# Is g_j(U,U) a function of Wootters lambdas of rho_jL?  compare with 2(sum l)^2-4 sum l^2
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
rng=np.random.default_rng(1)
for t in range(6):
    U=rand_frame(rng); psi=psi_of(*U)
    for j in range(3):
        g=gval_P(Pj(U,U,j)); l=wootters_lams(rho_jL(psi,j)); s=l.sum()
        print(t,j,'g',round(g,6),' P-bound',round(2*s**2-4*(l**2).sum(),6),' lams',np.round(l,4))
