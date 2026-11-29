# Adversarial search: hill-climb C to MAXIMISE gap = min_compression r(C') - r(C) (lemma violated iff gap>0).
# usage: adversary.py k steps seed mode(single|pair) pqeq unit
import numpy as np, sys, json
from core import Ctx, rand_rank2
k,steps,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); mode=sys.argv[4]
pqeq=bool(int(sys.argv[5])); unit=bool(int(sys.argv[6]))
d=3; ctx=Ctx(d,k); rng=np.random.default_rng(seed)
def gap(C,rr):
    C=C/np.linalg.norm(C); r=ctx.r(C)
    b,_=ctx.best_comp(C,mode,pqeq,unit,nstart=2,rng=rr)
    return b-r, r
N=d**k
F=rand_rank2(N,rng); C=F
g,r=gap(C,rng); best=(g,r,C.copy()); sig=0.3
hist=[]
for it in range(steps):
    # perturb the rank-2 factorisation of the current C via a random factor step
    U,s,Vh=np.linalg.svd(best[2]); Fp=U[:,:2]*s[:2]; Ap=Vh[:2].conj().T
    dF=rng.standard_normal(Fp.shape)+1j*rng.standard_normal(Fp.shape)
    dA=rng.standard_normal(Ap.shape)+1j*rng.standard_normal(Ap.shape)
    Cn=(Fp+sig*dF)@(Ap+sig*dA).conj().T
    gn,rn=gap(Cn,rng)
    if gn>best[0]: best=(gn,rn,Cn.copy())
    hist.append(best[0])
    if it%10==0: sig=max(0.02,sig*0.9)
    if it%20==0: print(f"it {it} best gap {best[0]:.4e} r {best[1]:.4f}",flush=True)
print(f"FINAL k={k} mode={mode} pqeq={pqeq} unit={unit} best gap {best[0]:.4e} at r(C)={best[1]:.4f}")
np.save(f'data/adv_k{k}_{mode}_pq{int(pqeq)}_u{int(unit)}_s{seed}.npy',best[2])
