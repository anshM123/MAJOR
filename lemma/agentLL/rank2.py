# min over copy-rank-2 vectors w = u1(x)v1 + u2(x)v2 (u,v in C^d (x) C^d) of <w,(F1+F2)w>/||w||^2   (n=2)
import torch, sys
torch.set_default_dtype(torch.float64)
d=int(sys.argv[1]); torch.manual_seed(0)
def F1F2(w):  # w indexed [i,j,k,l]: copy1 (i,j), copy2 (k,l); F1 swaps i<->k, F2 swaps j<->l
    return w.permute(2,1,0,3)+w.permute(0,3,2,1)
best=10
for t in range(8):
    P=torch.randn(8,d*d).requires_grad_(True)
    opt=torch.optim.LBFGS([P],max_iter=2000,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def W():
        u1,v1,u2,v2=[torch.complex(P[2*i],P[2*i+1]).reshape(d,d) for i in range(4)]
        return torch.einsum('ij,kl->ijkl',u1,v1)+torch.einsum('ij,kl->ijkl',u2,v2)
    def cl():
        opt.zero_grad(); w=W(); l=(torch.vdot(w.reshape(-1),F1F2(w).reshape(-1)).real)/(w.abs()**2).sum(); l.backward(); return l
    opt.step(cl)
    best=min(best,cl().item())
print('d',d,'min <w,(F1+F2)w>/|w|^2 over copy-rank 2:',best)
