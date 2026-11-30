"""adversarial search over complex symmetric qubit vectors v = sum_k c_k Dhat_k: maximise top(defl) or minimise lambda_min of T_v at s."""
import numpy as np, sys, time
from scipy.optimize import minimize
from schur_q import SymReduced
from core import dicke
n=int(sys.argv[1]); s=float(sys.argv[2]); mode=sys.argv[3]; nstart=int(sys.argv[4])
Dh=[dicke(n,k,d=2)/np.sqrt(dicke(n,k,d=2).sum()) for k in range(n+1)]
def vec(x):
    c=x[:n+1]+1j*x[n+1:]; return sum(c[k]*Dh[k] for k in range(n+1))
cnt=[0]
def obj(x):
    cnt[0]+=1
    S=SymReduced(vec(x),s,n); ev,evd=S.spectrum()
    return -evd.max() if mode=='up' else ev.min()
rng=np.random.default_rng(7)
best=None
for st in range(nstart):
    if st==0:
        x0=np.zeros(2*n+2); x0[n//2]=1
    elif st==1:
        x0=np.zeros(2*n+2); x0[n//2]=1; x0[n//2+1]=0.3
    else:
        x0=rng.normal(size=2*n+2)
    t=time.time()
    r=minimize(obj,x0,method='L-BFGS-B',options={'maxiter':60,'eps':1e-6})
    c=(r.x[:n+1]+1j*r.x[n+1:]); c/=np.linalg.norm(c)
    val=-r.fun if mode=='up' else r.fun
    print(f"n={n} s={s} {mode} start {st}: {val:.6f}  |c_k|={np.round(np.abs(c),3)}  [{time.time()-t:.0f}s, {cnt[0]} evals]",flush=True)
    if best is None or (val>best[0] if mode=='up' else val<best[0]): best=(val,c)
np.save(f"adv_sym_n{n}_{mode}.npy",best[1])
print("BEST",best[0])
