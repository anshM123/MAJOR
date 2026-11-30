# sanity: product norm of Gamma_s, compare with LL numbers; check form value equals reported value
import numpy as np, time
from unlib import *
for n,d,s in [(1,3,.5),(2,3,.5),(2,3,2/3),(2,3,.8),(2,4,.5),(2,5,.5),(3,3,.5),(3,3,2/3),(2,2,1.0),(2,3,1.0)]:
    lam=lam_s(n,s); ap=lambda z,n,d: apply_swapfun(lam,z,n,d)
    t=time.time(); v,(u,b,a,w)=prodnorm(ap,n,d,starts=20,ret=True)
    print(n,d,round(s,3),'N=%.10f'%v,'check %.10f'%abs(form(ap,u,b,a,w,n,d)),'%.1fs'%(time.time()-t),flush=True)
