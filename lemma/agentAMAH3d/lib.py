# shared helpers (torch), d_A=2,d_B=3 family data; matrices U: 2x3 (rows A, cols B)
import torch, numpy as np
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CD=torch.complex128
eps=torch.tensor([[0.,1.],[-1.,0.]],dtype=CD)
Pi=lambda X,Y: X.T@eps@Y
sym=lambda M:(M+M.T)/2
PL=[[1,2],[0,2],[0,1]]          # B-plane j = complement of j
def Sm(U0,U,p): return U0[:,p]@eps@U[:,p].T-U[:,p]@eps@U0[:,p].T
dd=lambda S,T: torch.trace(S)*torch.trace(T)-torch.trace(S@T)
def nuc(M): return torch.linalg.svdvals(M+1e-13*torch.eye(M.shape[0],dtype=M.dtype)).sum()
def fro(M): return torch.sqrt((M.abs()**2).sum()+1e-30)
def minimize(fun,x0,iters=400):
    x=torch.tensor(x0,requires_grad=True)
    opt=torch.optim.LBFGS([x],lr=1,max_iter=iters,tolerance_grad=1e-13,tolerance_change=1e-16,history_size=50,line_search_fn='strong_wolfe')
    def cl():
        opt.zero_grad(); v=fun(x); v.backward(); return v
    try: opt.step(cl)
    except Exception: pass
    with torch.no_grad(): return fun(x).item(), x.detach().clone()
def fam23(U0,V0,Us,Vs):
    Z=torch.stack([torch.stack([(Pi(U0,V).conj()*Pi(U,V0)).sum() for V in Vs]) for U in Us])
    DU=sum((sym(Pi(U0,U)).abs()**2).sum() for U in Us); DV=sum((sym(Pi(V0,V)).abs()**2).sum() for V in Vs)
    E0=(Pi(U0,V0).abs()**2).sum(); E1=sum((Pi(U,V).abs()**2).sum() for U in Us for V in Vs)
    return Z,DU,DV,E0,E1
def sig(U0,V0,Us,Vs,p,q):
    return torch.stack([torch.stack([dd(Sm(U0,U,p),Sm(V0,V,q)) for V in Vs]) for U in Us])
