# product-norm of Gamma_s = (1/s)(x)(I - s F) - (1/s-1) I for local dimension d (n sites). usage: n d [s]
import torch, sys, itertools
torch.set_default_dtype(torch.float64)
def marg(u,v,J,n,d):
    U=u.reshape((d,)*n); V=v.reshape((d,)*n).conj(); K=[i for i in range(n) if i not in J]
    lu=''.join(chr(97+i) for i in range(n)); lv=''.join(chr(97+i) if i in K else chr(65+i) for i in range(n))
    out=''.join(chr(97+i) for i in J)+''.join(chr(65+i) for i in J)
    M=torch.einsum(lu+','+lv+'->'+out,U,V); m=d**len(J); return M.reshape(m,m)
def form(x,b,a,y,lam,n,d):
    return sum(lam[len(J)]*torch.trace(marg(a,x,J,n,d)@marg(y,b,J,n,d)) for r in range(n+1) for J in itertools.combinations(range(n),r))
def search(n,d,lam,starts=6,seed=0):
    torch.manual_seed(seed); best=0
    for k in range(starts):
        P=torch.randn(8,d**n).requires_grad_(True)
        opt=torch.optim.LBFGS([P],max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def vecs():
            v=[torch.complex(P[2*i],P[2*i+1]) for i in range(4)]; return [w/w.norm() for w in v]
        def cl():
            opt.zero_grad(); l=-form(*vecs(),lam,n,d).abs(); l.backward(); return l
        opt.step(cl)
        with torch.no_grad(): best=max(best,form(*vecs(),lam,n,d).abs().item())
    return best
if __name__=="__main__":
    n=int(sys.argv[1]); d=int(sys.argv[2]); s=float(sys.argv[3]) if len(sys.argv)>3 else .5
    lam=[1.]+[(-s)**k/s for k in range(1,n+1)]
    print('n',n,'d',d,'s',s,'max',search(n,d,lam))
