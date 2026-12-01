"""General-n tools (n = 3, 4): C as 3^n x 3^n matrix, rank 2 via C = U V^dag."""
import numpy as np
from scipy.optimize import minimize
S=0.4
def mu(n): return 0.6**n/3

def Wop(C, n):
    """W^{(x)n} applied to C (matrix 3^n x 3^n)."""
    X=C.reshape((3,)*(2*n)).copy()
    for j in range(n):
        T=np.trace(X,axis1=j,axis2=n+j)
        T=np.expand_dims(np.expand_dims(T,j),n+j)
        X=X-S*T*np.eye(3).reshape([3 if k in (j,n+j) else 1 for k in range(2*n)])
    return X.reshape(3**n,3**n)

def ptr(C,n,i):
    return np.trace(C.reshape((3,)*(2*n)),axis1=i,axis2=n+i).reshape(3**(n-1),3**(n-1))

def embed_id(T,n,i):
    """T on n-1 sites (all but i) -> T (x) I_i, as 3^n matrix."""
    X=T.reshape((3,)*(2*(n-1)))
    X=np.expand_dims(np.expand_dims(X,i),n+i)*np.eye(3).reshape([3 if k in (i,n+i) else 1 for k in range(2*n)])
    return X.reshape(3**n,3**n)

def quants(C,n,grad=False):
    N=np.vdot(C,C).real; WC=Wop(C,n); q=np.vdot(C,WC).real; R=q/N
    bs=[];gb=[]
    for i in range(n):
        T=ptr(C,n,i); WT=Wop(T,n-1); b=np.vdot(T,WT).real/N; bs.append(b)
        if grad: gb.append((embed_id(WT,n,i)-b*C)/N)
    out=dict(N=N,R=R,b=np.array(bs))
    if grad: out['gR']=(WC-R*C)/N; out['gb']=gb
    return out

def C_of(x,n):
    D=3**n; k=2*D
    U=(x[:D*2]+1j*x[D*2:2*D*2]).reshape(D,2); V=(x[2*D*2:3*D*2]+1j*x[3*D*2:]).reshape(D,2)
    return U@V.conj().T,U,V
def x_of_C(C):
    u,s,vh=np.linalg.svd(C); U=u[:,:2]*np.sqrt(s[:2]); V=vh[:2].conj().T*np.sqrt(s[:2])
    return np.concatenate([U.real.ravel(),U.imag.ravel(),V.real.ravel(),V.imag.ravel()])
def real_grad(G,U,V):
    gU=2*(G@V); gV=2*(G.conj().T@U)
    return np.concatenate([gU.real.ravel(),gU.imag.ravel(),gV.real.ravel(),gV.imag.ravel()])

_THG=np.linspace(0,2*np.pi,25)[:-1]
def _grid_th(X):
    E=np.exp(1j*_THG)[None,:,None,None]; Xb=X[:,None]
    H=(E*Xb+np.conj(E)*np.conj(np.swapaxes(Xb,-1,-2)))/2
    w=np.linalg.eigvalsh(H); return _THG[np.argmax(w[...,1]+w[...,2],1)]
def _herm(e,X): return (e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2

def overlap(C,n,starts=6,iters=30,rng=None,warm=None):
    """sup over E=(P_i (x) prod_j a_j a_j^dag)/sqrt2 of |<E,C>|^2/|C|^2. Returns (ov, F, warm)."""
    if rng is None: rng=np.random.default_rng(1)
    N=np.vdot(C,C).real; T=C.reshape((3,)*(2*n)); best=(-1,None); newwarm={}
    L='abcdefgh'; Rl='ABCDEFGH'
    for i in range(n):
        sp=[j for j in range(n) if j!=i]
        A=[]
        for b in range(3): A.append({j:np.eye(3,dtype=complex)[b] for j in sp})
        for _ in range(starts):
            A.append({j:(lambda v: v/np.linalg.norm(v))(rng.standard_normal(3)+1j*rng.standard_normal(3)) for j in sp})
        if warm is not None and i in warm: A.append(dict(warm[i]))
        m=len(A); a={j:np.array([A[k][j] for k in range(m)]) for j in sp}
        th=np.zeros(m)
        sub=L[:n]+Rl[:n]
        def Xof(skip=None,P=None):
            ops=[T]; subs=[sub]
            for j in sp:
                if j==skip: continue
                ops+= [a[j].conj(), a[j]]; subs+=['m'+L[j],'m'+Rl[j]]
            if P is None: out='m'+L[i]+Rl[i]
            else:
                ops.append(P); subs.append('m'+Rl[i]+L[i]); out='m'+L[skip]+Rl[skip]
            return np.einsum(','.join(subs)+'->'+out,*ops,optimize=True)
        for it in range(iters):
            X=Xof()
            if it%10==0: th=_grid_th(X)
            e=np.exp(1j*th)[:,None,None]
            w,V=np.linalg.eigh(_herm(e,X)); P=np.einsum('mpk,mqk->mpq',V[:,:,1:],V[:,:,1:].conj())
            th=-np.angle(np.einsum('mqp,mpq->m',P,X))
            for j in sp:
                M=Xof(skip=j,P=P); e=np.exp(1j*th)[:,None,None]
                w,Uv=np.linalg.eigh(_herm(e,M)); a[j]=Uv[:,:,-1]
                z=np.einsum('ms,mst,mt->m',a[j].conj(),M,a[j]); th=-np.angle(z)
        X=Xof(); e=np.exp(1j*th)[:,None,None]
        w,V=np.linalg.eigh(_herm(e,X)); z=w[:,1]+w[:,2]; k=int(np.argmax(z))
        newwarm[i]={j:a[j][k] for j in sp}
        v=z[k]**2/2/N
        if v>best[0]:
            P=V[k][:,1:]@V[k][:,1:].conj().T
            F=np.ones((1,1))
            for j in range(n):
                F=np.kron(F, P if j==i else np.outer(a[j][k],a[j][k].conj()))
            best=(v,F)
    return best[0],best[1],newwarm

def ghz(n,a,b):
    D=3**n; C=np.zeros((D,D),complex); C[0,0]=a; o=int('1'*n,3); C[o,o]=b; return C
