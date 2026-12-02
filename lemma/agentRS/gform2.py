# candidates for g_j(U,V) closed form
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
from scipy.linalg import sqrtm
Sig=np.kron(Y,Y)
def PsiM(psi,j):
    T=psi.reshape(2,2,2,2); rest=[k for k in range(3) if k!=j]
    return np.transpose(T,[j,3]+rest).reshape(4,4)
rng=np.random.default_rng(2)
for t in range(4):
    U=rand_frame(rng); V=rand_frame(rng); pu=psi_of(*U); pv=psi_of(*V)
    for j in range(3):
        P=Pj(U,V,j); g=gval_P(P)
        # r values
        Ph=(P+P.conj().T)/2; w,Q=np.linalg.eigh(Ph); sq=Q@np.diag(np.sqrt(np.clip(w,0,None)))@Q.conj().T
        R=sq@Jyy@Ph.conj()@Jyy@sq; r=np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R+R.conj().T)/2),0,None)))[::-1]
        A=PsiM(pu,j); B=PsiM(pv,j)
        tau=A.T@Sig@B; mu=np.linalg.svd(tau,compute_uv=False)
        tauS=(tau+tau.T)/2; muS=np.linalg.svd(tauS,compute_uv=False)
        rho=rho_jL(pu,j); sig=rho_jL(pv,j); st=Jyy@sig.conj()@Jyy
        F=np.real(np.trace(sqrtm(sqrtm(rho)@st@sqrtm(rho))))**2; tr=np.real(np.trace(rho@st))
        print(t,j,'g',round(g,6),'| 2F-4tr',round(2*F-4*tr,6),'| mu',round(2*mu.sum()**2-4*(mu**2).sum(),6),'| muS',round(2*muS.sum()**2-4*(muS**2).sum(),6), ' r',np.round(r,4),' mu',np.round(mu,4))
    if t==0:
        P=Pj(U,U,0); 
