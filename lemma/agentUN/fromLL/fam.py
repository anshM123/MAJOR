# Family: x in (span{0,1})^{(x)n} arbitrary; y in span{ |2..2>, one site in {0,1} rest 2 } (<=1 'excitation' off 2).
# Pair supports orthogonal automatically. Maximise ||W(D)|| over the family.
import torch, itertools, sys
from g1lib import Wop, pair_pen
torch.set_default_dtype(torch.float64)
n=int(sys.argv[1]); torch.manual_seed(0)
idx_x=[i for i,w in enumerate(itertools.product(range(3),repeat=n)) if all(c<2 for c in w)]
idx_y=[i for i,w in enumerate(itertools.product(range(3),repeat=n)) if sum(c<2 for c in w)<=1]
def build(P):
    x=torch.zeros(3**n,dtype=torch.complex128); y=torch.zeros(3**n,dtype=torch.complex128)
    x[idx_x]=torch.complex(P[0][:len(idx_x)],P[1][:len(idx_x)]); y[idx_y]=torch.complex(P[2][:len(idx_y)],P[3][:len(idx_y)])
    return x/x.norm(), y/y.norm()
best=0
for k in range(6):
    P=torch.randn(4,max(len(idx_x),len(idx_y))).requires_grad_(True)
    opt=torch.optim.LBFGS([P],max_iter=2000,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); x,y=build(P); l=-torch.linalg.matrix_norm(Wop(torch.outer(x,y.conj()),n),2); l.backward(); return l
    opt.step(cl)
    with torch.no_grad():
        x,y=build(P); D=torch.outer(x,y.conj()); v=torch.linalg.matrix_norm(Wop(D,n),2).item(); best=max(best,v)
        print(k,'norm %.6f'%v,'slice %.1e'%pair_pen(D,n).item())
print('best',best)
