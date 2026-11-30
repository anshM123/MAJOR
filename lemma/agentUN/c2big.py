# C_2(n) at s=1/2 for n=4 (and 5): min over Schmidt-rank-2 xi (copy1|copy2) of <xi, (x)_i (I - (d/2) Om_i) xi> / ||xi||^2
# (= <xi,(W^{T_B})^{(x)n} xi>, W = I - F/2 Werner). C_2 <=> min >= 0.  Structured application (no dense matrix).
import torch, sys
torch.set_default_dtype(torch.float64); C=torch.complex128
n,d=int(sys.argv[1]),int(sys.argv[2]); starts=int(sys.argv[3]); t=d/2
def apply(X):  # X shape (d,)*n + (d,)*n  [copy1 sites, copy2 sites]
    for i in range(n):
        tr=torch.diagonal(X,dim1=i,dim2=n+i).sum(-1)          # contract a_i with b_i  -> sqrt(d)<Om_i|
        X=X-(t/d)*torch.movedim(torch.einsum('...,ab->...ab',tr,torch.eye(d,dtype=C)),(-2,-1),(i,n+i))
    return X
torch.manual_seed(0); best=9
for st in range(starts):
    P=torch.randn(4,d**n,2).requires_grad_(True)
    opt=torch.optim.LBFGS([P],max_iter=800,line_search_fn='strong_wolfe',tolerance_grad=1e-11,tolerance_change=1e-14)
    def val():
        A=torch.complex(P[0],P[1]); B=torch.complex(P[2],P[3])
        xi=(A@B.T).reshape((d,)*(2*n)); return (torch.vdot(xi.reshape(-1),apply(xi).reshape(-1)).real/(xi.abs()**2).sum())
    def cl():
        opt.zero_grad(); l=val(); l.backward(); return l
    opt.step(cl)
    with torch.no_grad(): v=val().item()
    best=min(best,v); print(st,v,flush=True)
print('n',n,'d',d,'min',best)
