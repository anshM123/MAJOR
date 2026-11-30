# n=2 extremals of N(Gamma_s): Schmidt coefficients of u,b,a,w and overlaps
import numpy as np, sys
from unlib import *
n=2; d=int(sys.argv[1]); s=float(eval(sys.argv[2]))
lam=lam_s(n,s); ap=lambda z,n,d: apply_swapfun(lam,z,n,d)
def sch(v): return np.round(np.linalg.svd(v.reshape(d,d),compute_uv=False)**2,3)
for seed in range(8):
    v,(u,b,a,w)=prodnorm(ap,n,d,starts=1,seed=seed,ret=True)
    val=form(ap,u,b,a,w,n,d)
    print('%.8f'%abs(val),'arg %.2f'%np.angle(val),'sch u',sch(u),'b',sch(b),'a',sch(a),'w',sch(w),
      '|<u,a>|%.2f |<b,w>|%.2f |<u,w>|%.2f |<b,a>|%.2f |<u,b>|%.2f |<a,w>|%.2f'%tuple(abs(np.vdot(p,q)) for p,q in [(u,a),(b,w),(u,w),(b,a),(u,b),(a,w)]))
