# explicit normal-form reduction for generic X (d=2): find M (A), G (L), W (B) with (M x W) X G = c0 * Xnf(c)
import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
from nf import Xnf, Ytoparts
def normal_form(X):
    t=ten(X); U0,U1=t[:,:,0],t[:,:,1]        # L-slices, A x B
    # roots of det(U0 + z U1) = a + b z + c z^2
    a=np.linalg.det(U0); c2=np.linalg.det(U1); b=np.linalg.det(U0+U1)-a-c2
    z=np.roots([c2,b,a])                       # two distinct roots (generic)
    R=[U0+zz*U1 for zz in z]                   # rank-one A x B matrices
    G1=np.array([[1,1],[z[0],z[1]]])           # new L-slices: U'_j = sum_k U_k G1[k,j]
    ab=[]
    for Rk in R:
        u,s,vh=np.linalg.svd(Rk); ab.append((u[:,0]*s[0],vh[0,:]))   # Rk = a b^T
    A=np.column_stack([ab[0][0],ab[1][0]]); M=np.linalg.inv(A)    # M a_k = e_k
    b0,b1=ab[0][1],ab[1][1]
    # rescale L so that ||b_k||=1 and <b0,b1> = c >= 0 ; B-unitary W: b0->e0, b1->(c,s)
    n0,n1=np.linalg.norm(b0),np.linalg.norm(b1); b0n,b1n=b0/n0,b1/n1
    ph=np.vdot(b0n,b1n); ph=ph/abs(ph); b1n=b1n/ph      # now <b0n,b1n> real >=0
    G2=np.diag([1/n0,1/(n1*ph)])
    c=np.vdot(b0n,b1n).real; e1=b1n-c*b0n; s=np.linalg.norm(e1); e1=e1/s
    W=np.vstack([b0n.conj(),e1.conj()])        # W b0n=e0, W b1n=(c,s)
    G=G1@G2; Mfull=np.kron(M,W)
    return Mfull,G,c
if __name__=="__main__":
    rng=np.random.default_rng(11); E=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]]))
    worst=0
    for it in range(200):
        X,Y=rnd(rng),rnd(rng)
        Mf,G,c=normal_form(X); Xn=Mf@X@G; Yn=Mf@Y@np.linalg.inv(G).conj().T
        err=nrm(Xn-Xnf(c)); worst=max(worst,err)
        # invariance: all quantities scale by |det M|^2 = |det Mf|^{1/2}... compare ratios
        k=abs(np.linalg.det(Mf))   # det(M x W)=det(M)^2 det(W)^2 -> |det M|^2
        q=lambda X,Y:(ellA(X,Y),0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y)),0.5*abs(dp(Sm(X,X),Sm(Y,Y))),0.5*abs(np.trace((X@Y.conj().T)@E@(X@Y.conj().T).T@E)))
        q0=np.array(q(X,Y))*k; q1=np.array(q(Xn,Yn))
        P,Q,R,U=Ytoparts(Yn); s=np.sqrt(1-c*c)
        Gy=0.5*(np.outer(P,U)+np.outer(U,P)-np.outer(Q,R)-np.outer(R,Q))
        q2=np.array([nrm(Q)**2+nrm(R)**2-2*c*np.vdot(P,U).real, np.sqrt(2*(1+c*c))*nrm(Gy),
                     s*abs(P[0]*U[1]-P[1]*U[0]-(Q[0]*R[1]-Q[1]*R[0])), s*abs(P[0]*U[1]-P[1]*U[0]+(Q[0]*R[1]-Q[1]*R[0]))])
        worst=max(worst,np.max(abs(q0-q1))/np.max(abs(q1)),np.max(abs(q1-q2))/np.max(abs(q1)))
        if it<3: print(np.round(q0,6),np.round(q1,6),np.round(q2,6),'c=%.3f'%c)
    print('worst relative error over 200 samples',worst)
