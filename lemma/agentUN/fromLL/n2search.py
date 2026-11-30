# Lemma L at n=2: slice = (x ⊥ y). max ||W(xy^†)||_op. Optionally fix X = I/sqrt3 (mode 'phi').
import torch, sys
from g1lib import Wop
torch.set_default_dtype(torch.float64)
mode=sys.argv[1] if len(sys.argv)>1 else 'free'; torch.manual_seed(int(sys.argv[2]) if len(sys.argv)>2 else 0)
phi=torch.eye(3,dtype=torch.complex128).reshape(-1)/3**.5
def xy(P):
    x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3])
    if mode=='phi': x=phi
    x=x/x.norm(); y=y-torch.vdot(x,y)*x; y=y/y.norm(); return x,y
for k in range(6):
    P=torch.randn(4,9).requires_grad_(True)
    opt=torch.optim.LBFGS([P],max_iter=2000,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
    def cl():
        opt.zero_grad(); x,y=xy(P); l=-torch.linalg.matrix_norm(Wop(torch.outer(x,y.conj()),2),2); l.backward(); return l
    for _ in range(3): opt.step(cl)
    with torch.no_grad():
        x,y=xy(P); sv=torch.linalg.svdvals(Wop(torch.outer(x,y.conj()),2))
        sx=torch.linalg.svdvals(x.reshape(3,3)); sy=torch.linalg.svdvals(y.reshape(3,3))
    print(mode,k,'norm %.8f'%sv[0],'sv2 %.4f'%sv[1],'schmidt x',sx.numpy().round(4),'y',sy.numpy().round(4))
