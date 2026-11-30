import numpy as np, itertools
from loclib import word, onex, ptr, Lop, fval
sy=np.array([[0,-1j],[1j,0]])
def emb_q(x,n):
    """qubit vector (2^n) -> qutrit (3^n) in levels {0,1}"""
    out=np.zeros(3**n,complex)
    for idx in itertools.product(range(2),repeat=n):
        out[int(''.join(map(str,idx)),3)]=x[int(''.join(map(str,idx)),2)]
    return out
def spinflip_C(x1,x2,n):
    A=np.outer(x1,x2)-np.outer(x2,x1); S=sy
    for _ in range(n-1): S=np.kron(S,sy)
    return A@S
def qubit_slice_res(C,n):
    # pair traces on qubit operator
    D=2**n; T=C.reshape((2,)*2*n); r=0
    for i,j in itertools.combinations(range(n),2):
        r+=np.sum(abs(np.trace(np.trace(T,axis1=j,axis2=j+n),axis1=i,axis2=i+n-1))**2)
    return r
def random_spinflip(n,seed,iters=200,start=None):
    """Gauss-Newton: find x1,x2 in (C^2)^n with spin-flip C on slice"""
    rng=np.random.default_rng(seed); N=2**n
    p=rng.standard_normal(4*N) if start is None else start
    def F(p):
        x1=p[:N]+1j*p[N:2*N]; x2=p[2*N:3*N]+1j*p[3*N:]
        C=spinflip_C(x1,x2,n); T=C.reshape((2,)*2*n); res=[]
        for i,j in itertools.combinations(range(n),2):
            t=np.trace(np.trace(T,axis1=j,axis2=j+n),axis1=i,axis2=i+n-1).ravel(); res+= [t.real,t.imag]
        nrm=np.sum(abs(C)**2)
        return np.concatenate(res+[[nrm-2.0]])
    for it in range(iters):
        r=F(p); 
        if np.linalg.norm(r)<1e-13: break
        J=np.zeros((len(r),len(p))); h=1e-7
        for a in range(len(p)):
            dp=np.zeros(len(p)); dp[a]=h; J[:,a]=(F(p+dp)-r)/h
        p=p-np.linalg.lstsq(J,r,rcond=None)[0]
    x1=p[:N]+1j*p[N:2*N]; x2=p[2*N:3*N]+1j*p[3*N:]
    return x1,x2,np.linalg.norm(F(p))
def to_XY(C):
    U,s,Vh=np.linalg.svd(C); return U[:,:2]*np.sqrt(s[:2]), Vh[:2].conj().T*np.sqrt(s[:2])
def spinflip_point(n,seed):
    x1,x2,res=random_spinflip(n,seed)
    Cq=spinflip_C(x1,x2,n)
    # embed qubit operator into qutrits
    D=3**n; idx=[int(''.join(map(str,t)),3) for t in itertools.product(range(2),repeat=n)]
    C=np.zeros((D,D),complex); C[np.ix_(idx,idx)]=Cq
    return C,res
def prodvec_point(n):
    x1=word([0]+[0]*(n-1)); x2=word([1]+[0]*(n-1)); y1=word([0]+[1]*(n-1)); y2=word([1]+[1]*(n-1))
    return np.outer(x1,y1.conj())+np.outer(x2,y2.conj())
def padded2_point(n,theta=0.0):
    # C_e = |10><10| - |01><01| (n=2 one-excitation), padded with |0><1|
    C=np.outer(word([1,0]+[0]*(n-2)),word([1,0]+[1]*(n-2)))-np.outer(word([0,1]+[0]*(n-2)),word([0,1]+[1]*(n-2)))
    return C
def spectator_point():
    # n=3: P2 (x) |phi><22|, phi=(|00>+|11>)/sqrt2 on sites 2,3
    phi=(word([0,0])+word([1,1]))/np.sqrt(2); y=word([2,2])
    return np.kron(np.diag([1,1,0]).astype(complex),np.outer(phi,y))
