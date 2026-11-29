import numpy as np, itertools
from rlib import *
k=3; L=Law(k)
C=extremal(k); print(L.law(C), law_star(k))
# check q formula vs E x^N
rng=np.random.default_rng(1)
D=27; U=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); V=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); C=U@V.conj().T
def q(C,t):
    k=3; T=C.reshape((3,)*6); s=0
    for J in itertools.product([0,1],repeat=k):
        X=T
        # partial trace over sites with J=1
        idx=list(range(6)); 
        Y=C.reshape((3,)*6)
        ein_in=list('abcdef'); ein_out=[]
        for i in range(k):
            if J[i]: ein_in[k+i]=ein_in[i]
        out=[ein_in[i] for i in range(k) if not J[i]]+[ein_in[k+i] for i in range(k) if not J[i]]
        R=np.einsum(''.join(ein_in)+'->'+''.join(out),Y)
        s+=(-t)**sum(J)*np.sum(abs(R)**2)
    return s
p=L.law(C); t=0.37; x=1-3*t
print(q(C,t)/np.sum(abs(C)**2), sum(p[n]*x**n for n in range(k+1)))
