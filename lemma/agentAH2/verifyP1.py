# verify identities used in the P1 proof: l_A(C)=<psi phi|L_A x F_L|psi phi>, G_A(psi)=D1^2, and F(rho,sigma) formula
import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
rng=np.random.default_rng(5)
dA,dB=3,3
c=lambda:(rng.standard_normal((dA,dB))+1j*rng.standard_normal((dA,dB)))
U0,U1,V0,V1=c(),c(),c(),c()
# psi in A x B x L
psi=np.stack([U0,U1],axis=-1); phi=np.stack([V0,V1],axis=-1)
def apply_LA_FL(psi,phi):
    T=np.einsum('abk,cdl->abkcdl',psi,phi)  # copy1 (a,b,k) copy2 (c,d,l)
    # F_L swaps k,l ; F_A swaps a,c
    FL=T.transpose(0,1,5,3,4,2); FAFL=FL.transpose(3,1,2,0,4,5)
    return np.vdot(T,FL-FAFL)
C=U0.reshape(-1)[:,None]@V0.reshape(-1)[None,:].conj()+U1.reshape(-1)[:,None]@V1.reshape(-1)[None,:].conj()
def trA(C): return np.einsum('aiaj->ij',C.reshape(dA,dB,dA,dB))
lA=np.vdot(C,C).real-np.vdot(trA(C),trA(C)).real
print('l_A(C)',lA,'psi form',apply_LA_FL(psi,phi))
def G(psi):
    T=np.einsum('abk,cdl->abkcdl',psi,psi)
    T=(T-T.transpose(3,1,2,0,4,5))/2; T=(T-T.transpose(0,1,5,3,4,2))/2
    return np.vdot(T,T).real
print('G_A(psi)',G(psi),'D1^2',D1(U0,U1)**2,' G_A(phi)',G(phi),D1(V0,V1)**2)
