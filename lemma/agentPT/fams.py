import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from ptlib import *
def ket(bits,d=2):
    v=np.zeros(d**len(bits)); idx=0
    for b in bits: idx=idx*d+b
    v[idx]=1; return v
def dicke(n,k):
    v=np.zeros(2**n)
    for S in itertools.combinations(range(n),k): v+=ket([1 if i in S else 0 for i in range(n)])
    return v/np.linalg.norm(v)
lams=np.linspace(-1,1,41); lams=lams[np.abs(lams)>1e-9]
for n in [4,5,6,7,8]:
    z=ket([0]*n); o=ket([1]*n)
    res={}
    def scan(name,f):
        best=(9,np.nan)
        for l in lams:
            X,Y=f(l)
            if np.linalg.matrix_rank(X)<2: continue
            I=info(X,Y,n,2)
            if I['slack']<best[0]: best=(I['slack'],l)
        res[name]=best
    scan('GHZ diag',lambda l:(np.stack([z,o],1),np.stack([z,l*o],1)))
    scan('GHZ anti',lambda l:(np.stack([z,o],1),np.stack([o,l*z],1)))
    scan('GHZ +-',lambda l:(np.stack([z+o,z-o],1),np.stack([z+o,l*(z-o)],1)))
    for k in range(1,n//2+1):
        a=dicke(n,0); b=dicke(n,k)
        scan(f'D0,D{k} diag',lambda l:(np.stack([a,b],1),np.stack([a,l*b],1)))
        scan(f'D0,D{k} anti',lambda l:(np.stack([a,b],1),np.stack([b,l*a],1)))
        if k==1: continue
        a=dicke(n,k-1)
        scan(f'D{k-1},D{k} diag',lambda l:(np.stack([a,b],1),np.stack([a,l*b],1)))
        scan(f'D{k-1},D{k} anti',lambda l:(np.stack([a,b],1),np.stack([b,l*a],1)))
    print(n,' '.join('%s:%.3f@%.2f'%(k,v[0],v[1]) for k,v in res.items()),flush=True)
