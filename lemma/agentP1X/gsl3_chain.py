# End-to-end numerical check of the d=3 proof of GSL' (all intermediate inequalities)
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'../agentPL1')
import numpy as np; from pl import ell, DAsq, DBsq
from red3 import lam2basis, mmat   # (red3 prints a demo on import; harmless)
eps=np.array([[0.,1.],[-1.,0.]]); E=np.kron(eps,eps)
def T22(X):  t=X.reshape(2,2,2); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)
def S22(X):  t=X.reshape(2,2,2); return np.einsum('bd,kl,abk,cdl->ac',eps,eps,t,t)
def T23(X):  t=X.reshape(2,3,2); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)    # A 2-dim, B 3-dim
def S32(X):  t=X.reshape(3,2,2); return np.einsum('bd,kl,abk,cdl->ac',eps,eps,t,t)    # A 3-dim, B 2-dim
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def ellg(C,dA,dB,S):
    T=C.reshape(dA,dB,dA,dB); a=np.einsum('aiaj->ij',T); b=np.einsum('iaja->ij',T); c=np.vdot(C,C).real
    return {'A':c-np.vdot(a,a).real,'B':c-np.vdot(b,b).real,'AB':c-np.vdot(a,a).real-np.vdot(b,b).real+abs(np.trace(C))**2}[S]
def sl2(rng):
    M=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); return M/np.sqrt(np.linalg.det(M))
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 3)
worst=dict(A_plane=np.inf,B_plane=np.inf,AB_block=np.inf,detid=0,DA_sum=0,total_vs_chain=np.inf,chain_vs_rhs=np.inf)
for it in range(400):
    X=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); Y=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))
    WA,WB,WAB=sl2(rng),sl2(rng),sl2(rng)
    std=[np.eye(3)[[0,1]],np.eye(3)[[0,2]],np.eye(3)[[1,2]]]
    m0=mmat(X@WAB,Y,std,std); u,s,vh=np.linalg.svd(m0)
    for UAa,UBb in [(u,vh.conj().T),(u.conj(),vh.T),(u,vh.T),(u.conj(),vh.conj().T)]:
        PA,PB=lam2basis(UAa),lam2basis(UBb); m2=mmat(X@WAB,Y,PA,PB)
        if np.abs(m2-np.diag(np.diag(m2))).max()<1e-9*np.abs(m2).max(): break
    else: raise SystemExit('no diag basis')
    sc=np.linalg.norm(X)**2*np.linalg.norm(Y)**2
    chain=0; lhs=0
    U0,U1=X[:,0].reshape(3,3),X[:,1].reshape(3,3); V0,V1=Y[:,0].reshape(3,3),Y[:,1].reshape(3,3)
    DA=np.sqrt(DAsq(U0,U1)*DAsq(V0,V1)); DB=np.sqrt(DBsq(U0,U1)*DBsq(V0,V1))
    dax=sum(np.linalg.norm(T23(np.kron(P,np.eye(3))@X))**2/4 for P in PA)
    worst['DA_sum']=max(worst['DA_sum'],abs(dax-DAsq(U0,U1))/DAsq(U0,U1))
    for j in range(3):
        Pa,Pb=PA[j],PB[j]
        XJ,YJ=np.kron(Pa,Pb)@X,np.kron(Pa,Pb)@Y
        tJ,sJ=dp(T22(XJ),T22(YJ)),dp(S22(XJ),S22(YJ))
        # A-plane alpha_j, B full
        Xa,Ya=np.kron(Pa,np.eye(3))@X,np.kron(Pa,np.eye(3))@Y
        lA=ellg(Xa@WA@Ya.conj().T,2,3,'A'); bA=-0.5*np.linalg.norm(T23(Xa))*np.linalg.norm(T23(Ya))+0.5*abs(sJ)
        worst['A_plane']=min(worst['A_plane'],(lA-bA)/sc)
        # B-plane beta_j, A full
        Xb,Yb=np.kron(np.eye(3),Pb)@X,np.kron(np.eye(3),Pb)@Y
        lB=ellg(Xb@WB@Yb.conj().T,3,2,'B'); bB=-0.5*np.linalg.norm(S32(Xb))*np.linalg.norm(S32(Yb))+0.5*abs(tJ)
        worst['B_plane']=min(worst['B_plane'],(lB-bB)/sc)
        detN=np.linalg.det((XJ@WAB).T@E@YJ)
        worst['detid']=max(worst['detid'],abs(detN-0.25*(tJ+sJ))/sc)
        chain+=bA+bB-0.5*(abs(tJ)+abs(sJ))
    lAB=ell(X@WAB@Y.conj().T,3,'AB')
    detsum=sum(abs(np.linalg.det((np.kron(PA[j],PB[j])@X@WAB).T@E@(np.kron(PA[j],PB[j])@Y))) for j in range(3))
    worst['AB_block']=min(worst['AB_block'],(lAB+2*detsum)/sc)
    total=ell(X@WA@Y.conj().T,3,'A')+ell(X@WB@Y.conj().T,3,'B')+lAB
    worst['total_vs_chain']=min(worst['total_vs_chain'],(total-chain)/sc)
    worst['chain_vs_rhs']=min(worst['chain_vs_rhs'],(chain+2*(DA+DB))/sc)
for k,v in worst.items(): print(k,v)
