# Random rank-2 C: lemma test. usage: run_random.py k n seed mode(single|pair) pqeq(0/1) unit(0/1) nstart
import numpy as np, sys, json
from multiprocessing import Pool
from core import Ctx, rand_rank2
k,n,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
mode=sys.argv[4]; pqeq=bool(int(sys.argv[5])); unit=bool(int(sys.argv[6])); nst=int(sys.argv[7])
d=3; ctx=Ctx(d,k)
def work(s):
    rng=np.random.default_rng(seed*100000+s)
    C=rand_rank2(d**k,rng); C/=np.linalg.norm(C)
    r=ctx.r(C)
    full,_=ctx.best_comp(C,mode=mode,pqeq=pqeq,unit=unit,nstart=nst,rng=rng)
    adapt,_=ctx.best_comp(C,mode=mode,pqeq=pqeq,unit=unit,nstart=0,rng=rng)
    return dict(r=r,best=full,adapt=adapt,ranks=ctx.local_support_ranks(C))
if __name__=='__main__':
    with Pool(4) as p: out=p.map(work,range(n))
    r=np.array([o['r'] for o in out]); b=np.array([o['best'] for o in out]); a=np.array([o['adapt'] for o in out])
    gap=b-r; agap=a-r; tol=1e-9
    full_rank=np.mean([all(x==(3,3) for x in o['ranks']) for o in out])
    print(f"k={k} mode={mode} pqeq={pqeq} unit={unit} nstart={nst} n={n}")
    print(f" r(C): min {r.min():.4f} median {np.median(r):.4f} max {r.max():.4f}; frac full local rank 3 at all copies {full_rank:.2f}")
    print(f" lemma holds (best<=r): {np.mean(gap<=tol):.4f}   worst gap max(best-r) = {gap.max():.3e}")
    print(f" adapted-only starts holds: {np.mean(agap<=tol):.4f}   worst adapted gap = {agap.max():.3e}")
    for th in [0.05,0.01]:
        m=r<th
        if m.sum(): print(f" weak form r<{th}: n={m.sum()} holds {np.mean(gap[m]<=tol):.3f} worst gap {gap[m].max():.3e}")
    print(f" mean best/r ratio: {np.mean(b/np.maximum(r,1e-12)):.3f}")
    tag=f"random_k{k}_{mode}_pq{int(pqeq)}_u{int(unit)}"
    json.dump(dict(r=r.tolist(),best=b.tolist(),adapt=a.tolist()),open(f"results/{tag}.json","w"))
