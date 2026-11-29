# t-local test: known inputs (I1,I2,I3,M2(t),EP3, M3(t)) + EP4(s') for s'<=s  =>  q4(s) >= mu4(s)?
import numpy as np, itertools
from math import comb
from plp import *
k=4
def qm(m,t,mu=0.0):
    def f(r):
        out=np.zeros(sum(r)+1); out[0]-=mu
        for J in itertools.product([0,1],repeat=m): out[sum(ri for ri,x in zip(r,J) if x)]+=(-t)**sum(J)
        return out
    return f
for s in [0.3,0.4,0.45,0.49]:
    extra=[(f'M3({t:.2f})',3,qm(3,t,(1-2*t)*(1-t)**2)) for t in np.linspace(0,.5,11)]
    extra+=[(f'EP4({sp:.3f})',4,qm(4,sp)) for sp in np.linspace(0,s,12)]
    Rw,names=rows(k,list(np.linspace(0,.5,11)),extra)
    obj=np.array([comb(k,j)*(-s)**j for j in range(k+1)]); v,res=lp_min(obj,k,Rw)
    print(f's={s}: LP min q4(s) = {v:.6f}   mu4(s) = {(1-2*s)*(1-s)**3:.6f}')
