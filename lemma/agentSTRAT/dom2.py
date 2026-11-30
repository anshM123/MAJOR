"""Optimised local Schur domination: M' = M_Schur(P) + K, K supported on (P^perp (x) C^3), M' >= 0,
minimise lambda with -lambda R <= M'^Gamma <= lambda R.  Real symmetric K suffices by symmetry? use complex Hermitian."""
import numpy as np, cvxpy as cp
from dom import ops, pt
def ptc(X):  # partial transpose on second factor for cvxpy 9x9 expr
    blocks=[[None]*3 for _ in range(3)]
    # X indices (i a),(j b) -> (i b),(j a): use explicit permutation matrices sum
    out=0
    for a in range(3):
        for b in range(3):
            Ea=np.zeros((3,3));Ea[a,b]=1
            # (I x |a><b|)^T contraction: X^Gamma = sum_{ab} (I x |b><a|) [ (I x <a|) X (I x |b>) ] ...
    return None
def PTmat():
    # linear map vec(X) -> vec(X^Gamma) as 81x81 permutation
    Pm=np.zeros((81,81))
    for i in range(3):
        for a in range(3):
            for j in range(3):
                for b in range(3):
                    src=(i*3+a)*9+(j*3+b); dst=(i*3+b)*9+(j*3+a)
                    Pm[dst,src]=1
    return Pm
PTM=PTmat()
def opt(s,P):
    W,R=ops(s)
    PI=np.kron(P,np.eye(3)); Qp=np.kron(np.eye(3)-P,np.eye(3))
    D=PI@W@PI
    M=W@PI@np.linalg.pinv(D,rcond=1e-12)@PI@W
    Kf=cp.Variable((9,9),symmetric=True)
    K=Qp@Kf@Qp
    Mp=M+K
    MG=cp.reshape(PTM@cp.vec(Mp,order='C'),(9,9),order='C')
    lam=cp.Variable()
    Rs=np.real(R)
    cons=[Mp>>0, lam*Rs-(MG+MG.T)/2>>0, lam*Rs+(MG+MG.T)/2>>0]
    pr=cp.Problem(cp.Minimize(lam),cons); pr.solve(solver='CLARABEL')
    return lam.value
for s in (0.34,0.36,0.4,0.45,0.49,0.5):
    l1=opt(s,np.diag([1.,0,0])); l2=opt(s,np.diag([1.,1,0]))
    f=np.log(1/l1)/np.log(l2/l1) if l1<1-1e-7 and l2>1 else float('nan')
    print("s=%.2f  lambda*_1=%.6f  lambda*_2=%.6f  budget fraction of 2-dim sites=%.4f   FLAG-5 budget=%.4f"%(s,l1,l2,f, np.log(1/(1-s)+0)/1 if False else np.log((1-s)/s)/np.log(1/s) ))
