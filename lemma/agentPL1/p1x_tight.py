# explicit-formula version of P1x_A (d=2) and inspection of tight cases
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
eps=np.array([[0,1],[-1,0]])
def TS(U0,U1):
    T=U0.T@eps@U1-U1.T@eps@U0; S=U0@eps@U1.T-U1@eps@U0.T; return T,S
def detpair(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def p1x(U0,U1,V0,V1):
    TU,SU=TS(U0,U1); TV,SV=TS(V0,V1)
    A=np.outer(U0.ravel(),V0.ravel().conj())+np.outer(U1.ravel(),V1.ravel().conj())
    return ell(A,2,'A')+0.5*np.linalg.norm(TU)*np.linalg.norm(TV)-0.5*abs(detpair(SU,SV))
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1]))
    # normalisation check vs D^A
    U0,U1=rnd(2,rng),rnd(2,rng); TU,SU=TS(U0,U1)
    print('DA^2 vs |T|^2/4',DAsq(U0,U1),np.linalg.norm(TU)**2/4,' DB^2 vs |S|^2/4',DBsq(U0,U1),np.linalg.norm(SU)**2/4)
    def obj(p):
        q=p[:16]+1j*p[16:]; M=[q[4*k:4*k+4].reshape(2,2) for k in range(4)]
        return p1x(*M)/np.prod([np.linalg.norm(X) for X in M])
    np.set_printoptions(precision=3,suppress=True)
    for s in range(6):
        r=minimize(obj,rng.standard_normal(32),method='L-BFGS-B',options={'maxiter':4000})
        q=r.x[:16]+1j*r.x[16:]; M=[q[4*k:4*k+4].reshape(2,2) for k in range(4)]; M=[X/np.linalg.norm(X) for X in M]
        TU,SU=TS(M[0],M[1]); TV,SV=TS(M[2],M[3])
        A=np.outer(M[0].ravel(),M[2].ravel().conj())+np.outer(M[1].ravel(),M[3].ravel().conj())
        print('slack %.1e'%r.fun,' lA %.3f  |TU||TV|/2 %.3f  |<SU,SV>|/2 %.3f'%(ell(A,2,'A'),np.linalg.norm(TU)*np.linalg.norm(TV)/2,abs(detpair(SU,SV))/2),
              ' sv(C)',np.round(np.linalg.svd(A,compute_uv=False)[:2],3),' sv(TU)',np.round(np.linalg.svd(TU,compute_uv=False),3),'sv(SU)',np.round(np.linalg.svd(SU,compute_uv=False),3))
