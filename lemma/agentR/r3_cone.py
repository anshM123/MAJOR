"""Normal cone of conv(law region) at p* (law of N*), k=3 or 4: cross-section by bisection along rays.
f is a function on {0..k} mod constants (f0=0); normalise sum f = 1 after shifting.  valid(f) <=> max_psi E f(N) = E f(N*)."""
import numpy as np, sys
from rlib import *
k=int(sys.argv[1]); ndir=int(sys.argv[2]); L=Law(k); ps=law_star(k)
def gap(f,starts=6):
    f=np.asarray(f,float)
    h,C=L.maximise(L.wdiag_from_f(f),starts=starts,seed=7,init=[extremal(k)])
    return h-f@ps, L.law(C)
x=np.linspace(-0.5,1,7)[:-1]
c=np.mean([1-x0**np.arange(k+1) for x0 in x],axis=0)   # interior-ish valid point
c=c/np.linalg.norm(c)
print("centre gap",gap(c)[0])
# orthonormal basis of complement of c within {f0=0}
B=np.eye(k+1)[:,1:]; B=B-np.outer(c,c@B); Q,_=np.linalg.qr(B); Q=Q[:,:k-1]
rng=np.random.default_rng(0)
if k==3:
    dirs=[np.array([np.cos(a),np.sin(a)]) for a in np.linspace(0,2*np.pi,ndir,endpoint=False)]
else:
    dirs=[v/np.linalg.norm(v) for v in rng.standard_normal((ndir,k-1))]
res=[]
for u in dirs:
    g=Q@u; lo,hi=0.0,4.0
    if gap(c+hi*g)[0]<1e-9: res.append((u,hi,None)); print("unbounded?",u); continue
    for _ in range(18):
        mid=(lo+hi)/2
        if gap(c+mid*g)[0]<1e-9: lo=mid
        else: hi=mid
    f=c+lo*g; gp,lw=gap(c+hi*g)
    fn=f/ (f[-1] if abs(f[-1])>1e-9 else 1)
    print(f"dir={np.round(u,3)} r={lo:.5f} f(bdry)={np.round(f,4)}  f/f_k={np.round(fn,4)} outside-maximiser law={np.round(lw,4)}",flush=True)
    res.append((u,lo,f))
np.save(f"r3_k{k}.npy",np.array([r[2] for r in res if r[2] is not None]))
