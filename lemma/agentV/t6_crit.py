# T6: the lemma at critical points. Identity (V.md Prop V2): Delta_PP(e) = (1-t) q'(C_ee) - m ||C_ee||^2.
# Collect local minima of r (random starts), keep those with m > 1e-8, and report
#   min_{i,e} [(1-t) q'(C_ee) - m||C_ee||^2] / ||C||^2   (P=Q lemma holds iff <= 0)
#   min_{i,P,Q} r(PCQ) - m                                   (full lemma holds iff <= 0)
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import MinMax
from scipy.optimize import minimize
k=int(sys.argv[1]); t=float(sys.argv[2]); ntr=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4])); N=3**k; Np=3**(k-1)
def blk(C,x,y,i):
    A=3**i; B=3**(k-1-i); T=C.reshape(A,3,B,A,3,B)
    return np.einsum('a,xayzbw,b->xyzw',x.conj(),T,y).reshape(Np,Np)
for tr in range(ntr):
    m,C,x=minimise_r(k,t=t,rng=rng,iters=30000)
    g=np.linalg.norm(rgrad_UV(x,k,t=t)[1]); m=r(C,k,t=t)
    sp=local_spectra(C,k)
    best_pp=np.inf
    for i in range(k):
        def f(y):
            e=y[:3]+1j*y[3:]; e=e/np.linalg.norm(e); X=blk(C,e,e,i)
            return (1-t)*np.vdot(X,Wapply(X,k-1,t=t)).real-m*np.vdot(X,X).real
        for s in range(4):
            res=minimize(f,rng.standard_normal(6),method='BFGS'); best_pp=min(best_pp,res.fun)
    if t==0.5:
        mm=MinMax(k,rng,nrand=4); bv=min(v for v,_ in mm.value(C,nrand=4))
    else:
        bv=np.nan
    print(f"crit {tr}: m={m:.6f} |grad|={g:.1e} nu3=",' '.join(f"({a[2]:.0e},{b[2]:.0e})" for a,b in sp),
          f" min_e Delta_PP={best_pp:+.3e}  min r(PCQ)-m={bv-m:+.3e}",flush=True)
