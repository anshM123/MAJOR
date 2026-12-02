"""Per-site decomposition test (qubits): Gamma(C') = sum_{U odd} (-1)^{[L in U]} |U\\L| p_U(C') for rank-2 C' on m qubit factors,
   last factor = L.  GS_n = 1/2 sum_j Gamma(Tr_j Psi Psi^+) for qubit sites.  Is Gamma >= 0 ?"""
import sys; sys.path.insert(0,'.')
import numpy as np, torch, itertools, math
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
def pT(V,m,d=2):
    X=V.reshape((d,)*m+(V.shape[1],)); f=[]
    for R in range(2**m):
        keep=[j for j in range(m) if R>>j&1]; rest=[j for j in range(m) if not R>>j&1]
        M=X.permute(*(keep+rest+[m])).reshape(d**len(keep),-1); G=M@M.conj().T; f.append((G.abs()**2).sum())
    f=torch.stack(f)
    H=torch.tensor([[(-1)**bin(R&T).count('1') for R in range(2**m)] for T in range(2**m)],dtype=torch.float64)/2**m
    return H@f
def Gamma(p,m):
    L=m-1; tot=0
    for U in range(2**m):
        k=bin(U).count('1')
        if k%2==0: continue
        cnt=k-(U>>L&1); sgn=-1 if (U>>L&1) else 1
        tot=tot+sgn*cnt*p[U]
    return tot
m=int(sys.argv[1]); rng=np.random.default_rng(0); D=2**m; best=1e9
for s in range(int(sys.argv[2])):
    x0=rng.standard_normal(4*D)
    def f(x):
        xt=torch.tensor(x,requires_grad=True); V=torch.complex(xt[:2*D],xt[2*D:]).reshape(D,2)
        p=pT(V,m); val=Gamma(p,m)/(p[1:].sum()); val.backward(); return val.item(),xt.grad.numpy()
    r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
print(f'm={m} factors (L last): min Gamma/mass = {best:.4e}')
