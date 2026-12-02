import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def ptrace_norm2(C, K, n, d):
    # C: d^n x d^n ; ||Tr_K C||^2
    T=C.reshape((d,)*n*2)
    for j in sorted(K, reverse=True):
        m=T.ndim//2
        T=np.trace(T, axis1=j, axis2=j+m)
    return np.sum(np.abs(T)**2)
for (n,d) in [(2,2),(3,2),(2,3),(3,3)]:
    p=torch.tensor(rng.standard_normal(8*d**n)); U,V=frame_from(p,n,d); P=Pmats(U,V,n)
    Un=U.reshape(2,-1).numpy().T; Vn=V.reshape(2,-1).numpy().T
    M=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); C=Un@M@Vn.conj().T
    err=0
    for S in nonempty(n):
        l=sum((-1)**len(K)*ptrace_norm2(C,K,n,d) for K in subsets(n) if set(K)<=set(S))
        err=max(err,abs(l-ellM(P[S],torch.tensor(M)).item()))
    # g vs min
    S=nonempty(n)[-1]; best=1e9
    for _ in range(5):
        f=lambda q: ellM(P[S],Mnorm(torch.tensor(q))).item()
        best=min(best,minimize(f,rng.standard_normal(8),method='BFGS').fun)
    print(n,d,'ell err',err,' g',gval(P[S]),' min',best, ' psd min eig', min(np.linalg.eigvalsh(P[S].numpy())))
