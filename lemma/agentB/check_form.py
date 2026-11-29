import numpy as np,sys
sys.path.insert(0,'/home/user/MAJOR/lemma/agentB')
from lib import *
rng=np.random.default_rng(1)
for n in [1,2,3]:
    N=3**n
    F=np.eye(9).reshape(3,3,3,3).transpose(0,1,3,2).reshape(9,9) # swap on 3x3
    W1=np.eye(9)-F/2
    # build W_n on replicas A=(sites) B=(sites): order sites (a1 b1)(a2 b2)...
    W=np.array([[1.]])
    for k in range(n): W=np.kron(W,W1)
    # reorder to (a1..an, b1..bn)
    perm=[2*k for k in range(n)]+[2*k+1 for k in range(n)]
    Wt=W.reshape((3,)*(4*n)).transpose(perm+[p+2*n for p in perm]).reshape(N*N,N*N)
    for t in range(3):
        u=rng.standard_normal(N); v=rng.standard_normal(N)
        for s in [1,-1]:
            lhs=v@Pmap(u,n,s)@v
            rhs=np.kron(u,v)@Wt@np.kron(u,v)+s*np.kron(u,u)@Wt@np.kron(v,v)
            print(n,s,lhs,rhs)
