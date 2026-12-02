import numpy as np, itertools
s=0.4; r=0.6
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def qd(C,n,d):
    T=C.reshape([d]*(2*n)); tot=0
    for J in itertools.product([0,1],repeat=n):
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        tot+=(-s)**sum(J)*np.sum(abs(Y)**2)
    return tot
def info(C,n,d):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T; N=np.sum(abs(C)**2); mu=r**n/3
    M=[U@m@Sg@Wp.conj().T for m in sig]
    G=np.array([[(qd(M[i]+M[j],n,d)-qd(M[i]-M[j],n,d)).real/4 for j in range(3)] for i in range(3)])
    lam=np.linalg.eigvalsh(G); q0=qd(C,n,d).real
    return q0/N/mu, lam/N/mu, (5*q0-(lam[0]+lam[1]-lam[2]))/N/mu, S[1]/S[0]
rng=np.random.default_rng(0)
for n,d in [(1,3),(2,3),(3,3)]:
    print('n=',n)
    for t in range(5):
        D=d**n; C=(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))@(rng.standard_normal((2,D))+1j*rng.standard_normal((2,D)))
        R,lam,sl,ratio=info(C,n,d); print('  R/mu=%.3f lam=%s PTslack=%.4f  sv-ratio=%.3f'%(R,np.round(lam,3),sl,ratio))
