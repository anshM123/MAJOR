"""Local domination constants for the C-adapted Schur certificate.
W = I - s|Omega><Omega| on C^3(ran) x C^3(coran) (vec space), R = W^Gamma = I - sF.
For a local ran-projector P (rank r), M = W (P x I) [ (P x I) W (P x I) ]^+ (P x I) W  (Schur term).
L = W^{(x)n} - (x) M_i annihilates (x)ran P_i (x) anything, and is PPT if prod lambda_i <= 1, where
lambda(P) = min{ lam : -lam R <= M^Gamma <= lam R }.  (two-sided domination tensorises)."""
import numpy as np
from scipy.linalg import eigh
def ops(s):
    Om=np.eye(3).ravel(); W=np.eye(9)-s*np.outer(Om,Om)
    F=np.zeros((9,9))
    for i in range(3):
        for j in range(3): F[i*3+j,j*3+i]=1
    R=np.eye(9)-s*F
    return W,R
def pt(M):
    return M.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9)
def lam(s,P):
    W,R=ops(s)
    PI=np.kron(P,np.eye(3))
    D=PI@W@PI
    M=W@PI@np.linalg.pinv(D,rcond=1e-12)@PI@W
    MG=pt(M)
    ev=eigh(MG,R,eigvals_only=True)   # generalized eigenvalues of M^G relative to R>0
    return np.abs(ev).max(), ev.min(), ev.max()
for s in (1/3,0.36,0.4,0.45,0.5):
    P1=np.diag([1.,0,0]); P2=np.diag([1.,1,0]); P3=np.eye(3)
    l1=lam(s,P1); l2=lam(s,P2); l3=lam(s,P3)
    kfrac = np.log(1/l1[0])/np.log(l2[0]/l1[0]) if l1[0]<1 and l2[0]>1 else float('nan')
    print("s=%.3f  lambda(rank1)=%.4f [%.4f,%.4f]  lambda(rank2)=%.4f [%.4f,%.4f]  lambda(rank3)=%.4f   max frac of rank-2 sites=%.4f"%(s,*l1,*l2,l3[0],kfrac))
