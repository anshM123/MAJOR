import numpy as np, sys
from loclib import *
from run3 import sector_weights
n=int(sys.argv[1]); seed=int(sys.argv[2])
rng=np.random.default_rng(seed); Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
X0,Y0=onex(Q[:,0],Q[:,1]); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
w,V=np.linalg.eigh(pt.G); Gi=V@np.diag(w**-0.5)@V.T; ev,EV=np.linalg.eigh(Gi@pt.H@Gi)
print('u',np.round(Q[:,0],3),'w',np.round(Q[:,1],3))
for j in np.where(ev>1e-7)[0][:8]:
    v=pt.K@(Gi@EV[:,j]); q,x,y=sector_weights(pt,v)
    Cd=pt.Cdot(v[None])[0]; dg=pt.digits
    # leak sites
    rows=np.where(np.any(dg==2,axis=1))[0]; lk=[]
    for k in range(n):
        rk=dg[:,k]==2; lk.append(round(float(np.sum(abs(Cd[rk])**2)+np.sum(abs(Cd[:,rk])**2)),3))
    print(round(ev[j],5),'(q,x,y)',np.round([q,x,y],3),'per-site leak',lk, 'num 2s in rows', sorted(set(int(np.sum(dg[r]==2)) for r in range(pt.D) if np.sum(abs(Cd[r])**2)>1e-8)))
