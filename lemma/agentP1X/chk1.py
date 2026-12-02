import sys; sys.path.insert(0,'.'); sys.path.insert(0,'../agentPL1')
import numpy as np; from core import *
import p1x_tight as old
rng=np.random.default_rng(1)
for it in range(3):
    X,Y=rnd(rng),rnd(rng)
    U0,U1=X[:,0].reshape(2,2),X[:,1].reshape(2,2); V0,V1=Y[:,0].reshape(2,2),Y[:,1].reshape(2,2)
    TU,SU=old.TS(U0,U1)
    print('T match',np.allclose(TU,Tm(X,X)),'S match',np.allclose(SU,Sm(X,X)),' p1x',p1xA(X,Y),old.p1x(U0,U1,V0,V1))
    Xs,Ys=slices_B(X),slices_B(Y)
    s1=sum(f(Xs[s]@Ys[t].conj().T) for s in range(2) for t in range(2))
    s2=sum(f(adj(Ys[t])@Xs[s]) for s in range(2) for t in range(2))
    rA=sum(x@x.conj().T for x in Xs); sA=sum(y@y.conj().T for y in Ys)
    s3=np.trace(rA@adj(sA)).real-nrm(Tm(X,Y))**2
    print('ellA',ellA(X,Y),s1,s2,s3)
    print('detS=detT=detR?',np.linalg.det(Sm(X,X)),np.linalg.det(Tm(X,X)),np.linalg.det(Rm(X,X)))
