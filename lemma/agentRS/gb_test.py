# GB: g_j(U,V) >= 2 F(rho,sig~) - 4 Tr(rho sig~)  ;  FOB: FO# with g replaced by that bound
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
Sig=np.kron(Y,Y)
def PsiM(psi,j):
    T=psi.reshape(2,2,2,2); rest=[k for k in range(3) if k!=j]
    return np.transpose(T,[j,3]+rest).reshape(4,4)
def bnd(pu,pv,j):
    mu=np.linalg.svd(PsiM(pu,j).T@Sig@PsiM(pv,j),compute_uv=False); return 2*mu.sum()**2-4*(mu**2).sum()
rng=np.random.default_rng(3); wg=9; wf=9; wfo=9
for t in range(400):
    U=rand_frame(rng); V=rand_frame(rng) if t%4 else [x.copy() for x in U]
    if t%7==0:  # perturb V near U
        V=[U[0]+0.3*(rng.standard_normal(8)+1j*rng.standard_normal(8)),U[1]+0.3*(rng.standard_normal(8))]; Q,_=np.linalg.qr(np.stack(V,1)); V=[Q[:,0],Q[:,1]]
    pu=psi_of(*U); pv=psi_of(*V)
    DU,XU,_=comps(pu); DV,XV,_=comps(pv)
    gs=[gval_P(Pj(U,V,j)) for j in range(3)]; bs=[bnd(pu,pv,j) for j in range(3)]
    wg=min(wg,min(g-b for g,b in zip(gs,bs)))
    wf=min(wf,sum(bs)+2*DU@DV-6*XU*XV); wfo=min(wfo,sum(gs)+2*DU@DV-6*XU*XV)
print('GB min',wg,' FOB min',wf,' FO# min',wfo)
