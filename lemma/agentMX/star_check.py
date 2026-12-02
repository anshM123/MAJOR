# Check the reformulation (*) of FP1 at anchors U0=I, V0=Lam (det Lam=1, Lam=diag(lam,1/lam)):
#  sum_k|Tr(Y_k^* Lam X_k Lam)| <= sqrt(sum||X_k^0||^2 sum||Y_k^0||^2) + sqrt(TrLam^2 sum_kl ||X_k Lam Y_l||^2)
# with U_k = adj(X_k), V_k = Lam Y_k.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from fp1_nf import fp1, adj, tl
rng=np.random.default_rng(5); err=0
for t in range(40):
    lam=np.exp(rng.uniform(-2,2)); L=np.diag([lam,1/lam]); K=rng.integers(1,4)
    Xs=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    Ys=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    a,b,c,_=fp1(np.eye(2),L,[adj(X) for X in Xs],[L@Y for Y in Ys])
    a2=sum(abs(np.trace(Y.conj().T@L@X@L)) for X,Y in zip(Xs,Ys))
    b2=np.sqrt(sum(np.linalg.norm(tl(X))**2 for X in Xs)*sum(np.linalg.norm(tl(Y))**2 for Y in Ys))
    c2=np.sqrt(np.trace(L@L)*sum(np.linalg.norm(X@L@Y)**2 for X in Xs for Y in Ys))
    err=max(err,abs(a-a2)/a,abs(b-b2)/b,abs(c-c2)/c)
print('(*) vs brute-force FP1, max rel err',err)
