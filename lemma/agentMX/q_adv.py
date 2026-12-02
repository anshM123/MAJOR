# (Q): for Y-family, min_E sum||Lam(Y_l-E_l)C^{-1/2}||^2 s.t. Tr(Lam^2 E_l)=0, sum||Lam E_l Lam||^2<=sum||Y_l^0||^2.
# value/TrLam^2 must be <=1. Dual: max_mu>=0 sum_l min_e [...] - mu*rho.
import numpy as np, sys
from scipy.optimize import minimize_scalar, minimize
def tl(X): return X-np.trace(X)/2*np.eye(2)
def qval(Ys,lam):
    L=np.diag([lam,1/lam]); C=sum(Y@Y.conj().T for Y in Ys)
    ev,Q=np.linalg.eigh(C); Cmh=Q@np.diag(ev**-0.5)@Q.conj().T
    H1=np.kron(L,Cmh.T); H1=H1.conj().T@H1; H2=np.kron(L,L.T); H2=H2.conj().T@H2
    c=np.diag(L@L).copy(); cv=np.array([c[0],0,0,c[1]],dtype=complex)
    P=np.linalg.svd(cv[None,:])[2][1:].conj().T   # null space basis (4x3)
    rho=sum(np.linalg.norm(tl(Y))**2 for Y in Ys); ys=[Y.ravel() for Y in Ys]
    def g(lmu):
        mu=np.exp(lmu); H=H1+mu*H2; M=P.conj().T@H@P; tot=-mu*rho
        for y in ys:
            ep=np.linalg.solve(M,P.conj().T@H1@y); e=P@ep
            tot+=np.vdot(y-e,H1@(y-e)).real+mu*np.vdot(e,H2@e).real
        return -tot
    r=minimize_scalar(g,bounds=(-30,30),method='bounded',options=dict(xatol=1e-10))
    # also mu->0 limit (constraint inactive)
    return max(-r.fun,-g(-30))/np.trace(L@L)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); K=int(sys.argv[2]); lam=float(sys.argv[3]); starts=int(sys.argv[4])
    def f(x):
        Ys=[(x[8*k:8*k+4]+1j*x[8*k+4:8*k+8]).reshape(2,2) for k in range(K)]
        try: return -qval(Ys,lam)
        except Exception: return 0
    best=0
    for s in range(starts):
        r=minimize(f,rng.standard_normal(8*K),method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-9,fatol=1e-12))
        r=minimize(f,r.x,method='Powell',options=dict(maxiter=4000))
        best=max(best,-r.fun)
    print('K',K,'lam',lam,'max (Q)-ratio - 1 = %.3e'%(best-1),flush=True)
