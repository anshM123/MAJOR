import sys; sys.path.insert(0,'.')
from opt import *
from dual import dual
def lam(X): return np.linalg.svd(Tm(X,X)/2,compute_uv=False)
def F2(X,Y):
    C=X@Y.conj().T; E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]]))
    return ellA(X,Y)+0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))-0.5*abs(np.trace(C@E@C.T@E))
def W2d(X,Y):
    C=X@Y.conj().T; E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]]))
    l,m=lam(X),lam(Y); return ellA(X,Y)+2*(l@m)-0.5*abs(np.trace(C@E@C.T@E))
def V1(X,Y): return ellA(X,Y)+0.5*abs(np.trace(Tm(X,X).conj()@Tm(Y,Y)))
def W2both(X,Y):
    C=X@Y.conj().T; E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]]))
    l,m=lam(X),lam(Y); return ellA(X,Y)+2*(l@m)-0.5*abs(np.trace(C@E@C.T@E))-0.5*abs(dp(Sm(X,X),Sm(Y,Y)))
X,Y=rnd(np.random.default_rng(0)),rnd(np.random.default_rng(1))
C=X@Y.conj().T; E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]]))
print('check TrCC~ vs <R,Rbar>',abs(np.trace(C@E@C.T@E)),abs(np.trace(Rm(X,X)@Rm(Y,Y).conj())))
for nm,fn in [('F2',F2),('W2dual',W2d),('V1',V1),('W2both',W2both)]:
    print(nm); run(fn,8,seed=7)
