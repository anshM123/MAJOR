import numpy as np, itertools
s=0.4; r=0.6
sig=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def qd(C,n,d=2):
    T=C.reshape([d]*(2*n)); tot=0
    for J in itertools.product([0,1],repeat=n):
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        tot+=(-s)**sum(J)*np.sum(abs(Y)**2)
    return tot
def herm(C,n,X,Y): return (qd(X+Y,n)-qd(X-Y,n))/4 + 0j  # Re-bilinear
for n in range(2,8):
    D=2**n; e0=np.zeros(D);e0[0]=1; e1=np.zeros(D);e1[-1]=1; U=np.stack([e0,e1],1)
    for sign in [1,-1]:
        C=np.outer(e0,e0)+sign*np.outer(e1,e1); N=2; mu=r**n/3
        Ms=[U@m@np.diag([1,sign])@U.conj().T for m in sig]   # C = U diag(1,sign) U^T ; SVD frame: Sigma=I, W'=U diag(1,sign)
        G=np.array([[ (qd(Ms[i]+Ms[j],n)-qd(Ms[i]-Ms[j],n)).real/4 for j in range(1,4)] for i in range(1,4)])
        lam=np.linalg.eigvalsh(G); q0=qd(C,n).real
        print(n,'GHZ%s'%('+' if sign>0 else '-'),'q/mu=%.3f  lam/mu=%s  PT slack(5q-(l2+l3-l1))/mu=%.3f  PT\' slack=%.3f'%(q0/N/mu,np.round(lam/N/mu,3),(5*q0-(lam[0]+lam[1]-lam[2]))/N/mu,(5*q0-lam[0])/N/mu))
