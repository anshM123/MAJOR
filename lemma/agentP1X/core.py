# core for P1x at d=2. X,Y: 4x2 (rows a*2+b, cols L index k). psi[a,b,k]=X[2a+b,k]
import numpy as np
eps=np.array([[0.,1.],[-1.,0.]])
def ten(X): return X.reshape(2,2,2)
def ellA(X,Y):
    C=X@Y.conj().T; T=C.reshape(2,2,2,2); trA=np.einsum('aiaj->ij',T)
    return np.vdot(C,C).real-np.vdot(trA,trA).real
def ellB(X,Y):
    C=X@Y.conj().T; T=C.reshape(2,2,2,2); trB=np.einsum('iaja->ij',T)
    return np.vdot(C,C).real-np.vdot(trB,trB).real
def Tm(X,Y):  # contract A and L: B x B
    return np.einsum('ac,kl,abk,cdl->bd',eps,eps,ten(X),ten(Y))
def Sm(X,Y):  # contract B and L: A x A
    return np.einsum('bd,kl,abk,cdl->ac',eps,eps,ten(X),ten(Y))
def Rm(X,Y):  # contract A and B: L x L
    return np.einsum('ac,bd,abk,cdl->kl',eps,eps,ten(X),ten(Y))
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def nrm(M): return np.linalg.norm(M)
def p1xA(X,Y):
    return ellA(X,Y)+0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))-0.5*abs(dp(Sm(X,X),Sm(Y,Y)))
def p1xB(X,Y):
    return ellB(X,Y)+0.5*nrm(Sm(X,X))*nrm(Sm(Y,Y))-0.5*abs(dp(Tm(X,X),Tm(Y,Y)))
def rnd(rng,shape=(4,2)): return rng.standard_normal(shape)+1j*rng.standard_normal(shape)
def slices_B(X):  # X_b : A x L
    t=ten(X); return [t[:,b,:] for b in range(2)]
def slices_A(X):  # A-slices: B x L
    t=ten(X); return [t[a,:,:] for a in range(2)]
def adj(M): return np.array([[M[1,1],-M[0,1]],[-M[1,0],M[0,0]]])
def f(M): return np.vdot(M,M).real-abs(np.trace(M))**2
