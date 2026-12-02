# (2,3) FS in normal form: functional Phi_hat and optimal split (SOCP) for given v-data and contraction G3 (3K x 3K)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np, cvxpy as cp
from nf23 import adj,tl,detp,sym_,nf_quant
e=np.array([[0.,1.],[-1.,0.]]); E2=np.eye(2)
def items(L,Ys,ys):
    """T[l][beta], beta=0,1 (y-items), 2 (Y0-item)"""
    return [[L@sym_(e@np.outer(E2[0],y))@L, L@sym_(e@np.outer(E2[1],y))@L, L@tl(Y)@e@L] for Y,y in zip(Ys,ys)]
def phihat(L,Ys,ys,G3):
    K=len(Ys); T=items(L,Ys,ys)
    Tt=[[sum(G3[3*l+be,3*k+b]*T[l][be] for l in range(K) for be in range(3)) for b in range(3)] for k in range(K)]
    out=[]
    for k in range(K):
        Phi=L@Ys[k].conj().T@L - Tt[k][2]@e
        phi=Tt[k][0]@E2[0]+Tt[k][1]@E2[1]
        out.append(np.hstack([Phi,phi[:,None]]))
    return out
def corr_matrix(Xs,xs,L,Ys,ys):
    K=len(Xs); T=items(L,Ys,ys)
    return np.array([[ (-np.trace(tl(X)@T[l][be]@e) if b==2 else x@T[l][be]@E2[b]) for l in range(K) for be in range(3)] for X,x in zip(Xs,xs) for b in range(3)])
def Wmat(L,Ys,ys):
    C=sum(np.hstack([Y,y[:,None]])@np.hstack([Y,y[:,None]]).conj().T for Y,y in zip(Ys,ys))
    return L@C@L
def DV2(Ys,ys): return sum(np.linalg.norm(tl(Y))**2+0.5*np.linalg.norm(y)**2 for Y,y in zip(Ys,ys))
def best_split(L,Ys,ys,Ph):
    K=len(Ph); W=Wmat(L,Ys,ys); Wi=np.linalg.inv(W); Wih=np.real_if_close(np.linalg.cholesky(Wi))  # Wi = R R^*
    Es=[cp.Variable((2,2),complex=True) for _ in range(K)]; et=[cp.Variable(2,complex=True) for _ in range(K)]
    cons=[cp.trace(E)==0 for E in Es]
    dterm=sum(cp.sum_squares(E)+2*cp.sum_squares(h) for E,h in zip(Es,et))
    cons.append(dterm<=DV2(Ys,ys))
    eterm=sum(cp.sum_squares(Wih.conj().T@(Ph[k]-cp.hstack([Es[k],cp.reshape(et[k],(2,1))]))) for k in range(K))
    pr=cp.Problem(cp.Minimize(eterm),cons); pr.solve()
    return pr.value/np.trace(L@L).real, [E.value for E in Es],[h.value for h in et]
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); K=int(sys.argv[2])
    c=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
    for t in range(int(sys.argv[3])):
        lam=np.exp(rng.standard_normal()); L=np.diag([lam,1/lam]).astype(complex)
        Ys=[c(2,2) for _ in range(K)]; ys=[c(2) for _ in range(K)]
        Xs=[c(2,2) for _ in range(K)]; xs=[c(2) for _ in range(K)]
        Mq=nf_quant(lam,Xs,xs,Ys,ys)[5]; Nm=corr_matrix(Xs,xs,L,Ys,ys)
        ratio=np.linalg.svd(Nm,compute_uv=False).sum()/np.linalg.svd(Mq,compute_uv=False).sum()
        # random unitary G3
        Q,_=np.linalg.qr(c(3*K,3*K))
        r,_,_=best_split(L,Ys,ys,phihat(L,Ys,ys,Q))
        print('corr const check %.6f   split energy ratio (need<=1) %.4f'%(ratio,r))
