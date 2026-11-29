import numpy as np, sys
from math import comb
from plp import *
from plp_cert import bern_obj
k=int(sys.argv[1]); mode=sys.argv[2] if len(sys.argv)>2 else 'base'
tg=[0.0] if mode=='base' else list(np.linspace(0,0.5,11))
extra=[]
if mode=='M3':   # add M3(t) (now proved) as inputs on 3 groups
    for t in np.linspace(0,0.5,11):
        mu=(1-2*t)*(1-t)**2
        def f(r,t=t,mu=mu):
            out=np.zeros(sum(r)+1); out[0]+=1-mu
            for i in range(3): out[r[i]]+=-t
            for i,j in [(0,1),(0,2),(1,2)]: out[r[i]+r[j]]+=t*t
            out[sum(r)]+=-t**3; return out
        extra.append((f'M3({t:.2f})',3,f))
Rw,names=rows(k,tg,extra)
print('k',k,'mode',mode,'rows',len(Rw))
for j in range(1,k):
    obj=bern_obj(k,j); target=comb(k-1,j)*2.0**(-j)
    v,res=lp_min(obj,k,Rw)
    print(f'  b_{j}: LP min {v:.9f} target {target:.9f}  gap {v-target:+.3e}  a={np.round(res.x,4)}')
for t in [0.3,0.4,0.45,0.49]:
    obj=np.array([comb(k,j)*(-t)**j for j in range(k+1)]); v,res=lp_min(obj,k,Rw); mu=(1-2*t)*(1-t)**(k-1)
    print(f'  M_k at t={t}: LP min {v:.7f} mu {mu:.7f} gap {v-mu:+.2e}')
