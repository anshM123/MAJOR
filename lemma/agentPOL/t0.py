import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pol import *
rng=np.random.default_rng(1)
for it in range(4):
    U=rand_frame(rng); V=rand_frame(rng)
    for j in range(3):
        r=rho_jL(frame_psi(U),j); s=rho_jL(frame_psi(V),j)
        gP=gval_P(Pj(U,V,j)); gi,_=ginf(r,s,rng)
        gP2=gval_P(Pj(U,U,j)); gi2,_=ginf(r,r,rng)
        lam=wootters_lams(r); cf=2*lam.sum()**2-4*(lam**2).sum()
        print(it,j,'UV: %.8f %.8f'%(gP,gi),' UU: %.8f %.8f cf %.8f'%(gP2,gi2,cf))
