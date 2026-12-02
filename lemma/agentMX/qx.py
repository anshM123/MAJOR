# (Qx): Phi_k = Z_k^* + sum_l H_lk (Z_l Lam^-2)^0, Z=Lam Y Lam.  Find N_k: Tr(Phi_k-N_k)=0, sum||Phi_k-N_k||^2<=sum||Y_k^0||^2,
#  minimize sum_{k,i} kappa_i^-1 ||f_i^* N_k||^2 ; need <= TrLam^2.
import numpy as np, cvxpy as cp, sys
tl=lambda X: X-np.trace(X)/2*np.eye(2)
def cost(Ys,H,lam):
    L=np.diag([lam,1/lam]); Li2=np.diag([lam**-2,lam**2]); K=len(Ys)
    C=sum(Y@Y.conj().T for Y in Ys); kap,F=np.linalg.eigh(L@C@L)
    Zs=[L@Y@L for Y in Ys]
    Phis=[Zs[k].conj().T+sum(H[l,k]*tl(Zs[l]@Li2) for l in range(K)) for k in range(K)]
    Ns=[cp.Variable((2,2),complex=True) for _ in range(K)]
    cons=[cp.trace(P-N)==0 for P,N in zip(Phis,Ns)]+[sum(cp.sum_squares(P-N) for P,N in zip(Phis,Ns))<=sum(np.linalg.norm(tl(Y))**2 for Y in Ys)]
    W=np.diag(kap**-0.5)@F.conj().T
    pr=cp.Problem(cp.Minimize(sum(cp.sum_squares(W@N) for N in Ns)),cons); pr.solve()
    return pr.value/(lam**2+lam**-2)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); mode=sys.argv[2]
    for lam in [1.0,0.6,0.3]:
        worst=0
        for K in [1,2,3]:
            for t in range(25):
                Ys=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
                G=rng.standard_normal((K,K))+1j*rng.standard_normal((K,K))
                H=np.linalg.qr(G)[0] if mode=='c' else G/np.linalg.norm(G)
                worst=max(worst,cost(Ys,H,lam))
        print(mode,'lam',lam,'max cost ratio',worst,flush=True)
