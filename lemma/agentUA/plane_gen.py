"""exact (symmetric-sector) scan of planes span{a, b} for symmetric qubit a, b given by Dicke coefficient vectors.
For a general plane both theta and a relative phase phi must be scanned: v = cos th a + e^{i phi} sin th b."""
import numpy as np, sys, time
from schur_q import SymReduced
from core import dicke
n=int(sys.argv[1]); s=float(sys.argv[2]); Mth=int(sys.argv[3]); Mph=int(sys.argv[4])
Dh=[dicke(n,k,d=2)/np.sqrt(dicke(n,k,d=2).sum()) for k in range(n+1)]
def vec(c): return sum(c[k]*Dh[k] for k in range(n+1) if c[k]!=0)
h=n//2
planes={}
e=np.eye(n+1)
planes[f"D{h},(D{h-1}+D{h+1})/r2"]=(e[h],(e[h-1]+e[h+1])/np.sqrt(2))
planes[f"D{h},(D{h-1}-D{h+1})/r2"]=(e[h],(e[h-1]-e[h+1])/np.sqrt(2))
planes[f"D{h},D{h+1}"]=(e[h],e[h+1]) if n%2==1 else (e[h],e[h+1])
for name,(a,b) in planes.items():
    best=np.inf; t=time.time()
    for th in np.linspace(0,np.pi/2,Mth+1):
        for ph in (np.linspace(0,np.pi,Mph,endpoint=False) if 0<th<np.pi/2 else [0.0]):
            v=np.cos(th)*vec(a)+np.exp(1j*ph)*np.sin(th)*vec(b)
            if np.isrealobj(v) or abs(ph)<1e-12: v=np.real(v)
            S=SymReduced(v,s,n); ev,evd=S.spectrum()
            if evd.max()<best: best,arg=evd.max(),(th,ph)
    print(f"n={n} s={s} plane span({name}): min over plane of top(defl) = {best:.5f} at theta={arg[0]:.3f}, phi={arg[1]:.3f} -> anchor-free: {best>1} [{time.time()-t:.0f}s]",flush=True)
