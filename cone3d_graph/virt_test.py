import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_virtual import *
seed=int(sys.argv[1]); ntr=int(sys.argv[2])
rng=np.random.default_rng(seed)
n=5
W={'half':[], 'rand':[], 'zero':[], 'one':[]}
for tr in range(ntr):
    slope=[0.3,0.6,0.9,0.97][tr%4]
    P=random_config(rng,n,slope)
    C=Config(P,n)
    for k in W:
        if k=='half': lam={p:0.5 for p in C.pairs}
        elif k=='rand': lam={p:float(rng.random()) for p in C.pairs}
        elif k=='zero': lam={p:0.0 for p in C.pairs}
        else: lam={p:1.0 for p in C.pairs}
        W[k].append(C.score(lam))
for k,v in W.items():
    v=np.array(v); print(k, 'min', v.min(), 'frac<-1e-3', np.mean(v<-1e-3))
