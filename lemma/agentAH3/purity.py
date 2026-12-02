# test  Q(rho) = sum_j Tr rho_j^2 - 2 sum_{j<k} Tr rho_jk^2 + 3 Tr rho^2 >= 0  for rank-r PSD rho on 3 qubits / qutrits
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from core import subsets, ptrace_K
def Q(C,d):
    n=3; P={}
    for K in subsets(n):
        M=ptrace_K(C,n,d,tuple(j for j in range(n) if j not in K)).reshape(d**len(K),d**len(K))  # keep K
        P[K]=np.trace(M@M).real if len(K)>0 else abs(np.trace(C))**2
    return sum(P[(j,)] for j in range(3))-2*sum(P[K] for K in P if len(K)==2)+3*P[(0,1,2)]
for d in (2,3):
  for r in (1,2,3):
    rng=np.random.default_rng(r); D=d**3
    def f(p):
        X=(p[:D*r]+1j*p[D*r:]).reshape(D,r); C=X@X.conj().T; return Q(C,d)/np.trace(C).real**2
    best=min(minimize(f,rng.standard_normal(2*D*r)).fun for _ in range(6))
    print('d=%d rank %d: min Q/(TrC)^2 = %.3e'%(d,r,best))
