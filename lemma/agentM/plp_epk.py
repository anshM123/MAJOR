# does the profile LP certify M_k (b_1..b_{k-1}) if EP_m (m<=k) are given as inputs?  (EP_4, EP_5 hypothetical)
import numpy as np, sys, itertools
from math import comb
from plp import *
from plp_cert import bern_obj
k=int(sys.argv[1]); mmax=int(sys.argv[2])
def EPm(m,t=0.5):
    def f(r):
        out=np.zeros(sum(r)+1)
        for J in itertools.product([0,1],repeat=m):
            out[sum(ri for ri,x in zip(r,J) if x)]+=(-t)**sum(J)
        return out
    return (f'EP{m}',m,f)
extra=[EPm(m) for m in range(4,mmax+1)]
Rw,names=rows(k,[0.0],extra)
for j in range(1,k):
    obj=bern_obj(k,j); target=comb(k-1,j)*2.0**(-j)
    v,res=lp_min(obj,k,Rw)
    print(f'k={k} EP up to {mmax}: b_{j}: LP min {v:.9f} target {target:.9f} gap {v-target:+.3e}')
    lam=-res.ineqlin.marginals
    for i in np.argsort(-lam)[:6]:
        if lam[i]>1e-9: print('      y=%.6f'%lam[i], names[i])
    print('      a3..: upper-bound mult', np.round(res.upper.marginals,5))
