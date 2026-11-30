"""stochastic hill climb over general complex v (full space, local dim d) maximising top(defl) of T_v at s."""
import numpy as np, sys, time
from core import Anchor, dicke
n=int(sys.argv[1]); d=int(sys.argv[2]); s=float(sys.argv[3]); start=sys.argv[4]; steps=int(sys.argv[5]); seed=int(sys.argv[6])
rng=np.random.default_rng(seed); N=d**n
def top(v):
    return Anchor(v,s,d=d).spectrum(k=1,tol=1e-7,which_list=('LA',))['LA'][-1]
if start=='dicke': v=dicke(n,n//2,d=d).astype(complex)
else: v=rng.normal(size=N)+1j*rng.normal(size=N)
v/=np.linalg.norm(v); best=top(v); step=0.3; t=time.time()
for it in range(steps):
    w=v+step*(rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(2*N); w/=np.linalg.norm(w)
    val=top(w)
    if val>best: v,best=w,val; step*=1.1
    else: step*=0.97
    if it%50==49: print(f"  n={n} d={d} start={start} seed={seed} it={it+1} best={best:.6f} step={step:.3g} [{time.time()-t:.0f}s]",flush=True)
print(f"FINAL n={n} d={d} start={start} seed={seed}: max top(defl) = {best:.6f}",flush=True)
np.save(f"adv_full_n{n}_d{d}_{start}_{seed}.npy",v)
