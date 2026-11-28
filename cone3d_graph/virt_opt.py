import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_virtual import *
seed=int(sys.argv[1]); ntr=int(sys.argv[2]); iters=int(sys.argv[3])
rng=np.random.default_rng(seed)
n=5
for tr in range(ntr):
    slope=[0.3,0.6,0.9,0.97][tr%4]
    P=random_config(rng,n,slope)
    C=Config(P,n)
    s0=C.score({p:0.5 for p in C.pairs},detail=True)
    if s0[0]>-1e-3: continue
    best,lam=optimise(C,rng,iters)
    print(tr,slope,'half',round(s0[0],4),s0[1][:4],'-> opt',round(best,4),flush=True)
