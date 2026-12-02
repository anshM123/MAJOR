import numpy as np, itertools, sys
from scipy.optimize import minimize
s=0.4; r=0.6
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
n=int(sys.argv[1]); D=2**n; rng=np.random.default_rng(int(sys.argv[2])); mu=r**n/3
subs=list(itertools.product([0,1],repeat=n))
def qd(C):
    T=C.reshape([2]*(2*n)); tot=0
    for J in subs:
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        tot+=(-s)**sum(J)*np.sum(abs(Y)**2)
    return tot
def bil(X,Y): return (qd(X+Y)-qd(X-Y))/4
def pt(C,which):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T; N=np.sum(abs(C)**2)
    M=[U@m@Sg@Wp.conj().T for m in sig]
    G=np.array([[bil(M[i],M[j]) for j in range(3)] for i in range(3)]); lam=np.linalg.eigvalsh(G); q0=qd(C)
    v= 5*q0-(lam[0]+lam[1]-lam[2]) if which=='PT' else 5*q0-lam[0]
    return v/N/mu, q0/N/mu
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
for which in ['PT','PTp']:
    worst=9
    for t in range(int(sys.argv[3])):
        res=minimize(lambda p: pt(unpack(p),which)[0],rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':1500})
        v,R=pt(unpack(res.x),which); worst=min(worst,v)
        print(which,'n=%d start %d slack/mu=%.5f R/mu=%.4f'%(n,t,v,R),flush=True)
        if v<-1e-6: np.save(f'ptviol_{which}_n{n}_{t}.npy',res.x)
    print(which,'WORST',worst,flush=True)
