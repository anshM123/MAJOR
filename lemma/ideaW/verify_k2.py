"""Independent, loop-based recomputation at k=2 (no einsum, no core.py partial traces)."""
import numpy as np, sys
from core import rand_FA, D_val

def q2(C):
    T = C.reshape(3,3,3,3)
    t1 = np.zeros((3,3),complex); t2=np.zeros((3,3),complex)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                t1[b,c] += T[a,b,a,c]   # trace copy 1 -> operator on copy 2
                t2[b,c] += T[b,a,c,a]   # trace copy 2 -> operator on copy 1
    tr = sum(C[i,i] for i in range(9))
    return (np.sum(abs(C)**2) - 0.5*np.sum(abs(t1)**2) - 0.5*np.sum(abs(t2)**2) + 0.25*abs(tr)**2)

def red2(P, i):
    T = P.reshape(3,3,3,3); R=np.zeros((3,3),complex)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                if i==0: R[b,c]+=T[b,a,c,a]
                else: R[b,c]+=T[a,b,a,c]
    return R

def D2(F,A):
    C = F@A.conj().T
    # orthonormal bases via SVD of C itself (independent of F,A)
    U,s,Vh = np.linalg.svd(C); U=U[:,:2]; V=Vh.conj().T[:,:2]
    PF = U@U.conj().T; PA=V@V.conj().T
    r = lambda X: q2(X).real/np.sum(abs(X)**2)
    rs=[]
    for i in range(2):
        w,E=np.linalg.eigh(red2(PF,i)); P=E[:,1:]@E[:,1:].conj().T
        w2,E2=np.linalg.eigh(red2(PA,i)); Q=E2[:,1:]@E2[:,1:].conj().T
        if i==0: PP=np.kron(P,np.eye(3)); QQ=np.kron(Q,np.eye(3))
        else: PP=np.kron(np.eye(3),P); QQ=np.kron(np.eye(3),Q)
        rs.append(r(PP@C@QQ))
    return min(rs)-r(C), r(C), rs

rng=np.random.default_rng(12345)
for s in range(200):
    F,A=rand_FA(2,rng)
    d1=D_val(F,A,2); d2,r0,rs=D2(F,A)
    if s<5 or d2>0.07: print(s, d1, d2, r0, rs)
