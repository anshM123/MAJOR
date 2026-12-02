# normal form: psi = |0 e0 0> + |1 m1 1>, m1=(c,s). X_b = diag(m0_b, m1_b) (A x L)
import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
def Xnf(c):
    s=np.sqrt(1-c*c); t=np.zeros((2,2,2)); t[0,0,0]=1; t[1,0,1]=c; t[1,1,1]=s
    return t.reshape(4,2).astype(complex)
def Ytoparts(Y):
    t=ten(Y)   # t[a,b,k]; slice Y_b = t[:,b,:] = [[p,q],[r,u]]
    P=t[0,:,0]; Q=t[0,:,1]; R=t[1,:,0]; U=t[1,:,1]; return P,Q,R,U
def nf2_lhs_rhs(c,P,Q,R,U):
    s=np.sqrt(1-c*c)
    G=0.5*(np.outer(P,U)+np.outer(U,P)-np.outer(Q,R)-np.outer(R,Q))
    ell=nrm(Q)**2+nrm(R)**2-2*c*np.vdot(P,U).real
    pl=P[0]*U[1]-P[1]*U[0]+Q[0]*R[1]-Q[1]*R[0]
    return ell, np.sqrt(2*(1+c*c))*nrm(G), s*abs(pl), G
if __name__=="__main__":
    rng=np.random.default_rng(0)
    for c in [0.3,0.8]:
        X=Xnf(c); Y=rnd(rng)
        E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]])); C=X@Y.conj().T
        ell,p1,corr,G=nf2_lhs_rhs(c,*Ytoparts(Y))
        print(ellA(X,Y),ell,'  P1',0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y)),p1,'  corr',0.5*abs(np.trace(C@E@C.T@E)),corr)
