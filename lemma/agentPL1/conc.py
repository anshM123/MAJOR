# d=2: three-qubit (A,B,L) structure. Psi_U = u0|0>_L + u1|1>_L.
import numpy as np
sy=np.array([[0,-1j],[1j,0]]); YY=np.kron(sy,sy)
def lam_wootters(rho):
    R=rho@YY@rho.conj()@YY
    ev=np.sort(np.sqrt(np.abs(np.linalg.eigvals(R))))[::-1]
    return ev
def psi(U0,U1):  # tensor [a,b,l]
    return np.stack([U0,U1],axis=-1)
def rhoAL(P): # trace out b
    return np.einsum('abl,cbm->alcm',P,P.conj()).reshape(4,4)
def rhoBL(P):
    return np.einsum('abl,acm->blcm',P,P.conj()).reshape(4,4)
def cq(U0,U1):
    P=psi(U0,U1); out={}
    for k,r in (('A',rhoAL(P)),('B',rhoBL(P))):
        l=lam_wootters(r); out['c'+k]=max(0,l[0]-l[1]-l[2]-l[3])/2; out['G'+k]=np.sum(l**2)/4; out['l'+k]=l
    return out
