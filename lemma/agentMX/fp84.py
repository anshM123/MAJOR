# family single-plane P1x at (d_A,d_B)=(2,3):  ||Z_A||_1 + 1/4||sigma_w||_1 <= DA_U DA_V + sqrt(E0 E1)   (test; mode 'F' uses Frobenius)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import minimize
torch.set_default_dtype(torch.float64)
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); mode=sys.argv[4]
eps=torch.tensor([[0.,1.],[-1.,0.]],dtype=torch.complex128)
Pi=lambda X,Y: X.T@eps@Y
sym=lambda M: (M+M.T)/2
Sm=lambda U0,U: U0[:,:2]@eps@U[:,:2].T-U[:,:2]@eps@U0[:,:2].T
dd=lambda S,T: torch.trace(S)*torch.trace(T)-torch.trace(S@T)
def nuc(M): return torch.linalg.svdvals(M+1e-13*torch.eye(M.shape[0],dtype=M.dtype)).sum()
def f(x):
    c=lambda o: torch.complex(x[o:o+6],x[o+6:o+12]).reshape(2,3)
    U0=c(0); V0=c(12); Us=[c(24+12*k) for k in range(K)]; Vs=[c(24+12*K+12*k) for k in range(K)]
    Z=torch.stack([torch.stack([(Pi(U0,V).conj()*Pi(U,V0)).sum() for V in Vs]) for U in Us])
    sg=torch.stack([torch.stack([dd(Sm(U0,U),Sm(V0,V)) for V in Vs]) for U in Us])
    lhs=nuc(Z)+(nuc(sg) if mode=='1' else torch.sqrt((sg.abs()**2).sum()+1e-30))/4
    DU=sum((sym(Pi(U0,U)).abs()**2).sum() for U in Us); DV=sum((sym(Pi(V0,V)).abs()**2).sum() for V in Vs)
    E0=(Pi(U0,V0).abs()**2).sum(); E1=sum((Pi(U,V).abs()**2).sum() for U in Us for V in Vs)
    rhs=torch.sqrt(DU*DV+1e-30)+torch.sqrt(E0*E1+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(24+24*K),iters=800); best=min(best,v)
print('family P1x (2,3) mode',mode,'K',K,'min rel slack %.3e'%best,flush=True)
