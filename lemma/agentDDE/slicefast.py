"""Fast rank-r M-slice minimisation via reduced matrices: t_J = sum_ab Tr(M^u_ba M^v_ab), M^u_ab = Tr_{J^c}(u_a u_b^dag).
objective sum_{|J|<=M}(-s)^|J| t_J + mu sum_{|J|=M+1} t_J, over ||C||^2.  usage: n M s starts rank"""
import numpy as np, sys, itertools, time
from scipy.optimize import minimize
def setup(n,M,s,r):
    subs=[J for k in range(M+2) for J in itertools.combinations(range(n),k)]
    D=3**n
    perms={J:(list(J)+[i for i in range(n) if i not in J]) for J in subs}
    def mats(W,J):  # W: (r, 3,...,3) -> X: (r, 3^|J|, rest)
        p=perms[J]; return np.transpose(W,[0]+[1+i for i in p]).reshape(r,3**len(J),-1)
    def unmat(G,J):
        p=perms[J]; inv=np.argsort(p); return np.transpose(G.reshape([r]+[3]*n),[0]+[1+i for i in inv])
    def F(x,mu,ret=False):
        z=x.reshape(2,r,D,2); U=z[0,...,0]+1j*z[0,...,1]; V=z[1,...,0]+1j*z[1,...,1]
        Ut=U.reshape([r]+[3]*n); Vt=V.reshape([r]+[3]*n)
        f=0; gU=np.zeros((r,D),complex); gV=np.zeros((r,D),complex); tl={}
        for J in subs:
            k=len(J); c=(-s)**k if k<=M else mu
            X=mats(Ut,J); Y=mats(Vt,J)
            Mu=np.einsum('axy,bzy->abxz',X,X.conj()); Mv=np.einsum('axy,bzy->abxz',Y,Y.conj())
            t=np.real(np.einsum('baxz,abzx->',Mu,Mv)); tl[J]=t; f+=c*t
            if ret: continue
            gX=np.einsum('abxz,bzy->axy',Mv,X); gY=np.einsum('abxz,bzy->axy',Mu,Y)
            gU+=c*unmat(gX,J).reshape(r,D); gV+=c*unmat(gY,J).reshape(r,D)
        Gu=U.conj()@U.T; Gv=V.conj()@V.T     # Gu[a,b]=<u_a,u_b>
        N=np.real(np.sum(Gu*Gv.T))
        if ret: return {J:t/N for J,t in tl.items()}
        dNu=np.einsum('ba,bd->ad',Gv,U)  # sum_b <v_b,v_a> u_b
        dNv=np.einsum('ba,bd->ad',Gu,V)
        val=f/N; gu=(gU-val*dNu)/N; gv=(gV-val*dNv)/N
        g=np.stack([np.stack([gu.real,gu.imag],-1),np.stack([gv.real,gv.imag],-1)])*2
        return val,g.reshape(-1)
    return F, 4*r*D
if __name__=="__main__":
    n=int(sys.argv[1]); M=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4]); r=int(sys.argv[5])
    F,nx=setup(n,M,s,r); rng=np.random.default_rng(n*31+M*7+r)
    for st in range(starts):
        x=rng.standard_normal(nx); t0=time.time()
        for mu in [1,10,100,1e3]:
            o=minimize(F,x,args=(mu,),jac=True,method='L-BFGS-B',options={'maxiter':6000,'gtol':1e-10,'ftol':1e-14}); x=o.x
        tl=F(x,0,True); viol=sum(t for J,t in tl.items() if len(J)==M+1)
        val=sum((-s)**len(J)*t for J,t in tl.items() if len(J)<=M)
        S=[sum(t for J,t in tl.items() if len(J)==k)/3**k for k in range(M+1)]
        print("n=%d M=%d s=%.2f rank=%d r=%.6f viol=%.1e S_k=%s p=%s t=%.0fs"%(n,M,s,r,val,viol,np.round(S,4),np.round([tl[(i,)]/3 for i in range(n)],3),time.time()-t0),flush=True)
