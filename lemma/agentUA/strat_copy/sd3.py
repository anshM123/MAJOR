import numpy as np
from sd2 import lam, Wb
def wstate(b):
    v=np.zeros(3**b,complex)
    for s_ in range(b):
        idx=[0]*b; idx[s_]=1; v[np.ravel_multi_index(idx,(3,)*b)]=1
    return v
rng=np.random.default_rng(1)
for s in (0.4,0.45,0.5):
    WR=Wb(s,3)
    out=[]
    for name,v in (("W",wstate(3)),("GHZ",np.array([1 if i in (0,13,26) else 0 for i in range(27)],complex)),
                   ("rand",rng.normal(size=27)+1j*rng.normal(size=27))):
        lo,hi,_=lam(v,s,3,WR); out.append("%s:[%.4f,%.4f]"%(name,lo,hi))
    print("s=%.2f b=3 "%s+"  ".join(out),flush=True)
