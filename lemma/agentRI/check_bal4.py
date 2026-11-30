"""Check the three-replica strong-balance values (tau at one site, sigma elsewhere) on a random complex plane of the
[[4,2,2]]_3 code (stabilisers XXXX, Z Z Z^2 Z^2), N = 4, against the exact values from span{g, h}, N = 3."""
import numpy as np, itertools, rep3 as R, cert_rep3 as C
from sitealg import X1, Z1
N=4
X=X1(); Z=Z1()
def kr(*ms):
    out=np.array([[1.0+0j]])
    for m in ms: out=np.kron(out,m)
    return out
Z2=Z@Z; SX=kr(X,X,X,X); SZ=kr(Z,Z,Z2,Z2)
P=sum(np.linalg.matrix_power(SX,a) for a in range(3))/3 @ (sum(np.linalg.matrix_power(SZ,b) for b in range(3))/3)
ev,V=np.linalg.eigh((P+P.conj().T)/2); code=V[:,ev>0.5]; print('code dim',code.shape[1])
rng=np.random.default_rng(0)
Q,_=np.linalg.qr(code@(rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)))); Pi=Q@Q.conj().T
# strong balance check
for s in range(N):
    for k in range(2):
        for l in range(2):
            T=np.outer(Q[:,k],Q[:,l].conj()).reshape((3,)*8)
            idx=list(range(8)); 
            M=np.einsum(T,[0,1,2,3,4,5,6,7] if False else list(range(8)),list(range(8)))
bv=C.balance_values_exact()
err=0
for t in range(6):
    for s in range(6):
        taus=[R.PERMS[s]]*N; taus[1]=R.PERMS[t]
        err=max(err,abs(R.T_explicit(Pi,N,taus)-float(bv[(t,s)])))
print('max deviation of balance values at N=4:',err)
