import numpy as np, sys
from scipy.optimize import minimize
s=0.4; r=0.6
n=int(sys.argv[1]); Kc=int(sys.argv[2]); d=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4])); starts=int(sys.argv[5])
def unpack(p):
    i=0
    def take(sh):
        nonlocal i; m=int(np.prod(sh)); a=p[i:i+m]+1j*p[i+m:i+2*m]; i+=2*m; return a.reshape(sh)
    P=take((Kc,n,d)); Q=take((Kc,n,d)); X=take((Kc,2)); Y=take((Kc,2))
    P/=np.linalg.norm(P,axis=2,keepdims=True); Q/=np.linalg.norm(Q,axis=2,keepdims=True)
    return P,Q,X,Y
npar=2*(2*Kc*n*d+4*Kc)
def Kmat(P,Q,X,Y):
    pp=np.einsum('kja,lja->klj',P.conj(),P); qq=np.einsum('kja,lja->klj',Q.conj(),Q); pq=np.einsum('kja,lja->klj',P.conj(),Q)
    # E[k,l,k',l'] = prod_j ( <p_k|p_k'><q_l|q_l'> - s <p_k|q_l'><q_l|p_k'> )
    E=np.prod(np.einsum('aAj,bBj->abABj',pp,qq) - s*np.einsum('aBj,bAj->abABj',pq,pq.conj().transpose(1,0,2)),axis=4)
    GP=np.prod(pp,axis=2); GQ=np.prod(qq,axis=2)
    S=X.conj().T@GP@X; w,v=np.linalg.eigh(S)
    if w.min()<1e-10: return None
    Sm=v@np.diag(w**-0.5)@v.conj().T; Sp=v@np.diag(w**0.5)@v.conj().T
    A=X@Sm; B=Y@Sp
    K=np.einsum('kc,ld,klKL,KC,LD->cdCD',A.conj(),B.conj(),E,A,B).reshape(4,4)
    N=np.trace(B.conj().T@GQ@B).real
    return (K+K.conj().T)/2, N
F=np.zeros((4,4)); 
for c in range(2):
    for dd in range(2): F[c*2+dd,dd*2+c]=1
th=np.linspace(0,np.pi/2,25); ph=np.linspace(0,2*np.pi,25,endpoint=False)
def maxa(K):
    best=-1e18
    def a_(t,f):
        x0=np.array([np.cos(t),np.exp(1j*f)*np.sin(t)]); x1=np.array([-np.exp(-1j*f)*np.sin(t),np.cos(t)])
        return sum((np.kron(x,x).conj()@K@np.kron(x,x)).real for x in [x0,x1])
    for t in th:
        for f in ph: best=max(best,a_(t,f))
    return best
def obj(p,ret=False):
    out=Kmat(*unpack(p))
    if out is None: return 1e3
    K,N=out; mu=r**n/3
    q=np.trace(K@F).real; T=np.trace(K).real
    pt=(2*maxa(K)-(T-2*q))/N/mu
    if ret: return pt, q/N/mu
    return pt
worst=9
for t in range(starts):
    res=minimize(obj,rng.standard_normal(npar),method='Powell',options={'maxiter':6000,'xtol':1e-5,'ftol':1e-8})
    v,R=obj(res.x,True); worst=min(worst,v)
    print('n=%d K=%d d=%d start %d PTslack/mu=%.5f  R/mu=%.4f'%(n,Kc,d,t,v,R),flush=True)
    if v<-1e-4: np.save(f'PTviol_n{n}_K{Kc}_d{d}_{t}.npy',res.x)
print('WORST',worst)
