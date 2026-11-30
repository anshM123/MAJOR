"""Lift the top (deflated) generalized eigenvector of the reduced pencil to the full qubit space and evaluate
<x|M^Gamma|x>/<x|R|x> and <x|(R - M^Gamma)|x> with the independent full-space code (core.Anchor, d=2)."""
import numpy as np, sys, time
from scipy.linalg import eigh
from schur_q import SymReduced
from core import Anchor, dicke
n=int(sys.argv[1]); k=int(sys.argv[2]); s=float(sys.argv[3]) if len(sys.argv)>3 else 0.4
v=dicke(n,k,d=2)
S=SymReduced(v,s,n)
RF=S.R@S.F; Qc,_=np.linalg.qr(RF,mode='complete'); C=Qc[:,S.F.shape[1]:]
ev,U=eigh(C.T@S.MG@C, C.T@S.R@C)
y=C@U[:,-1]
print("reduced top(defl) =",ev[-1])
N=2**n; X=np.zeros((N,N))
for c,(j2,a,b) in enumerate(S.idx):
    Uj=S.SB[j2]; X+=y[c]*(Uj[:,a,:]@Uj[:,b,:].T)/np.sqrt(Uj.shape[2])
x=X.reshape(-1)
t=time.time(); A=Anchor(v,s,d=2)
MGx=A.MG(x); Rx=A.loc(x,A.R9)
num=x@MGx; den=x@Rx
print("full-space: <x|M^G|x>/<x|R|x> = %.6f   <x|(R-M^G)|x>/|x|^2 = %.3e   [%.0fs]"%(num/den,(den-num)/(x@x),time.time()-t))
# symmetry check: residual of generalized eigen-equation in full space
res=MGx-ev[-1]*Rx
print("full-space residual |M^G x - lam R x|/|R x| = %.2e"%(np.linalg.norm(res)/np.linalg.norm(Rx)))
np.save(f"evec_D{n}_{k}_s{s}.npy",X)
