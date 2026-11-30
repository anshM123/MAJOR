# abstract inductive step witnesses: G' in swap algebra on 1 site with N(G')<=1 (and Theta'<=1, C_2), but N(Lambda(G'))>1
import numpy as np
from unlib import apply_swapfun, prodnorm, form
from step1 import Lam, E, F
d=3
def sch(v): return np.round(np.linalg.svd(v.reshape(d,d),compute_uv=False)**2,4)
for s,(a,b) in [(.5,(-1,1)),(2/3,(-1,1)),(.5,(-1,2/3)),(2/3,(-1,2/3))]:
    lam=Lam({E:a,F:b},1,s); ap=lambda z,n,d: apply_swapfun(lam,z,n,d)
    v,(u,bb,aa,w)=prodnorm(ap,2,d,starts=10,ret=True)
    print('s=%.3f Gp=%gI+%.3fF  N(Lambda)=%.10f'%(s,a,b,v),'sch u',sch(u),'b',sch(bb),'a',sch(aa),'w',sch(w),
          '|<u,a>| %.3f |<b,w>| %.3f |<u,b>| %.3f |<u,w>| %.3f'%(abs(np.vdot(u,aa)),abs(np.vdot(bb,w)),abs(np.vdot(u,bb)),abs(np.vdot(u,w))))
# exact candidate: all four = phi (max entangled) 
phi=np.eye(d).reshape(-1)/np.sqrt(d)
for s,(a,b) in [(.5,(-1,1)),(2/3,(-1,1)),(.5,(-1,2/3)),(2/3,(-1,2/3))]:
    lam=Lam({E:a,F:b},1,s); ap=lambda z,n,d: apply_swapfun(lam,z,n,d)
    print('phi^4 value',s,a,b,form(ap,phi,phi,phi,phi,2,d))
