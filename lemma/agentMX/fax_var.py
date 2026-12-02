# Variants of family P1x_A in normal-form variables (U0=I,V0=Lam): Z[k,l]=<Lam Y_l Lam, X_k>, s[k,l]=Tr(X_k^0 Lam Y_l^0 Lam^-1)
#  (b) ||Z||_1 + ||s||_F <= sqrt(sum|X0|^2 sum|Y0|^2) + sqrt(TrLam^2 sum||X_k Lam Y_l||^2)
#  (c) ||Z||_1 + ||s||_1 <= same
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import minimize
torch.set_default_dtype(torch.float64)
K=int(sys.argv[1]); mode=sys.argv[2]; lam=float(sys.argv[3]); starts=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
L=torch.diag(torch.tensor([lam,1/lam],dtype=torch.complex128)); Li=torch.diag(torch.tensor([1/lam,lam],dtype=torch.complex128))
I2=torch.eye(2,dtype=torch.complex128); tl=lambda X: X-torch.trace(X)/2*I2
def nuc(M): return torch.linalg.svdvals(M+1e-14*torch.eye(M.shape[0],dtype=M.dtype)).sum()
def f(x):
    c=lambda o: torch.complex(x[o:o+4],x[o+4:o+8]).reshape(2,2)
    Xs=[c(8*k) for k in range(K)]; Ys=[c(8*K+8*k) for k in range(K)]
    Z=torch.stack([torch.stack([torch.vdot((L@Y@L).reshape(-1),X.reshape(-1)) for Y in Ys]) for X in Xs])
    s=torch.stack([torch.stack([torch.trace(tl(X)@L@tl(Y)@Li) for Y in Ys]) for X in Xs])
    lz=nuc(Z) if mode in 'bc' else sum(torch.sqrt(Z[k,k].abs()**2+1e-30) for k in range(K))
    ls=torch.sqrt((s.abs()**2).sum()+1e-30) if mode in 'ab' else nuc(s)
    D=torch.sqrt(sum((tl(X).abs()**2).sum() for X in Xs)*sum((tl(Y).abs()**2).sum() for Y in Ys)+1e-30)
    E=torch.sqrt((lam**2+lam**-2)*sum(((X@L@Y).abs()**2).sum() for X in Xs for Y in Ys)+1e-30)
    return (D+E-lz-ls)/(D+E)
best=9
for st in range(starts):
    v,x=minimize(f,rng.standard_normal(16*K),iters=800); best=min(best,v)
print('mode',mode,'K',K,'lam',lam,'min rel slack %.3e'%best,flush=True)
