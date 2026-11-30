import numpy as np, time
from sd2 import lam, Wb
def dicke(b,k):
    v=np.zeros(3**b,complex)
    import itertools
    for S in itertools.combinations(range(b),k):
        idx=[0]*b
        for s_ in S: idx[s_]=1
        v[np.ravel_multi_index(idx,(3,)*b)]=1
    return v
s=0.4
rng=np.random.default_rng(5)
# adversarial search at b=3 (stochastic hill climbing on lambda_max)
WR=Wb(s,3)
for start in range(4):
    v=dicke(3,1) if start==0 else rng.normal(size=27)+1j*rng.normal(size=27)
    v=v/np.linalg.norm(v); best=lam(v,s,3,WR)[1]; step=0.3
    for it in range(150):
        w=v+step*(rng.normal(size=27)+1j*rng.normal(size=27))/np.sqrt(54); w/=np.linalg.norm(w)
        val=lam(w,s,3,WR)[1]
        if val>best: v,best=w,val
        else: step*=0.98
    print("b=3 s=0.4 hill-climb start %d: max lambda_max = %.6f"%(start,best),flush=True)
# b=4 structured vectors
WR=Wb(s,4)
for name,v in (("W4",dicke(4,1)),("Dicke4,2",dicke(4,2)),("rand",rng.normal(size=81)+1j*rng.normal(size=81))):
    t=time.time(); lo,hi,_=lam(v,s,4,WR); print("b=4 s=0.4 %s: [%.4f, %.4f] %.0fs"%(name,lo,hi,time.time()-t),flush=True)
