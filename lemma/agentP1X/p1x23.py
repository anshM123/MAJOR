# P1x at (d_A=2, d_B=d): ell_A(C) >= -2 D^A_X D^A_Y + 1/2 sum_{k<l} |<S^{kl}_X, S^{kl}_Y>_det|   (fixed B basis)
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
eps=np.array([[0.,1.],[-1.,0.]])
dB=int(sys.argv[1]) if len(sys.argv)>1 else 3
def ellA(X,Y):
    C=X@Y.conj().T; T=C.reshape(2,dB,2,dB); trA=np.einsum('aiaj->ij',T)
    return np.vdot(C,C).real-np.vdot(trA,trA).real
def ten(X): return X.reshape(2,dB,2)
def Tm(X): t=ten(X); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)
def Skl(X,k,l):
    t=ten(X); return np.einsum('kl,ak,cl->ac',eps,t[:,k,:],t[:,l,:])-np.einsum('kl,ak,cl->ac',eps,t[:,l,:],t[:,k,:])
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
pairs=[(k,l) for k in range(dB) for l in range(k+1,dB)]
def corr(X,Y): return 0.5*sum(abs(dp(Skl(X,k,l),Skl(Y,k,l))) for k,l in pairs)
def slack(p,w=1.0):
    n=8*dB; q=p[:n]+1j*p[n:]; X=q[:n//2].reshape(2*dB,2); Y=q[n//2:].reshape(2*dB,2)
    s=ellA(X,Y)+0.5*np.linalg.norm(Tm(X))*np.linalg.norm(Tm(Y))-w*corr(X,Y)
    return s/(np.linalg.norm(X)**2*np.linalg.norm(Y)**2)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
    # sanity: dB=2 should reproduce P1x
    for w in [0.0,1.0]:
        best=[]
        for s in range(int(sys.argv[3]) if len(sys.argv)>3 else 8):
            r=minimize(slack,rng.standard_normal(16*dB),args=(w,),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
        print('dB=%d weight %.1f'%(dB,w),sorted(best)[:5],flush=True)
