# Product-vector norm of R_lam = sum_J lam_{|J|} F_J on two copies of (C^3)^n:
#  sup |<x (x) b, R (a (x) y)>| over unit x,b,a,y in (C^3)^n.  lam_0=1, lam_1=-1, lam_k free (k>=2).
# Evaluate <x(x)b, F_J (a(x)y)> = Tr[ Tr_{J^c}(a x^dag) Tr_{J^c}(y b^dag) ] (matrices on J).
import torch, sys, itertools
torch.set_default_dtype(torch.float64)
def marg(u,v,J,n):  # Tr_{J^c}(u v^dag) as matrix on J sites
    U=u.reshape((3,)*n); V=v.reshape((3,)*n).conj(); K=[i for i in range(n) if i not in J]
    lu=''.join(chr(97+i) for i in range(n)); lv=''.join(chr(97+i) if i in K else chr(65+i) for i in range(n))
    out=''.join(chr(97+i) for i in J)+''.join(chr(65+i) for i in J)
    M=torch.einsum(lu+','+lv+'->'+out,U,V); d=3**len(J); return M.reshape(d,d)
def form(x,b,a,y,lam,n):
    s=0
    for r in range(n+1):
        for J in itertools.combinations(range(n),r):
            s=s+lam[r]*torch.trace(marg(a,x,J,n)@marg(y,b,J,n))
    return s
def run(n,lam,starts=8,seed=0):
    torch.manual_seed(seed); best=0
    for k in range(starts):
        P=torch.randn(8,3**n).requires_grad_(True)
        opt=torch.optim.LBFGS([P],max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def vecs():
            v=[torch.complex(P[2*i],P[2*i+1]) for i in range(4)]; return [w/w.norm() for w in v]
        def cl():
            opt.zero_grad(); x,b,a,y=vecs(); l=-form(x,b,a,y,lam,n).abs(); l.backward(); return l
        opt.step(cl)
        with torch.no_grad(): v=form(*vecs(),lam,n).abs().item()
        best=max(best,v)
    return best
if __name__=='__main__':
    n=int(sys.argv[1]); lams=[float(t) for t in sys.argv[2].split(',')]
    print(n,lams,run(n,[1.,-1.]+lams))
