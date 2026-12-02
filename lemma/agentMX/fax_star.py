# FAx in (*) variables (site-A normal form U0=I, V0=Lam, det Lam=1, U=adj X, V=Lam Y); compare with brute force
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from fam2 import fam
adj=lambda X: np.trace(X)*np.eye(2)-X; tl=lambda X: X-np.trace(X)/2*np.eye(2)
rng=np.random.default_rng(3); err=0
for t in range(30):
    lam=np.exp(rng.uniform(-1.5,1.5)); L=np.diag([lam,1/lam]); Li=np.linalg.inv(L); K=rng.integers(1,4)
    Xs=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    Ys=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
    r=fam(np.eye(2),L,[adj(X) for X in Xs],[L@Y for Y in Ys])
    sig=np.array([[4*np.trace(tl(X)@L@tl(Y)@Li) for Y in Ys] for X in Xs])
    zA=np.array([np.trace(Y.conj().T@L@X@L) for X,Y in zip(Xs,Ys)])
    zAB=np.array([np.conj(np.trace(L@Y))*np.trace(L@X) for X,Y in zip(Xs,Ys)])
    E1AB=sum(abs(np.trace(L@Y@X))**2 for X in Xs for Y in Ys)
    err=max(err,np.abs(np.abs(r['sig'])-np.abs(sig)).max()/np.abs(sig).max(),np.abs(np.abs(r['zA'])-np.abs(zA)).max(),
            np.abs(np.abs(r['zAB'])-np.abs(zAB)).max()/np.abs(zAB).max(), abs(r['E1AB']-E1AB)/E1AB, abs(r['E0AB']-np.trace(L)**2))
print('max rel err',err)
