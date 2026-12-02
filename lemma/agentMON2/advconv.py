"""a_m = avg_{|R|=m} Tr C_R^2 (Tr C = 1).  Test Delta^2 a_m >= 0 for rank-r PSD C.  Minimise Delta^2 a_m / (sum_{k>=1}P_k)."""
import sys; sys.path.insert(0,'.')
import numpy as np, torch, math
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
def fvec(V,n,d):
    r=V.shape[1]; X=V.reshape((d,)*n+(r,)); f=[]
    for R in range(2**n):
        keep=[j for j in range(n) if R>>j&1]; rest=[j for j in range(n) if not R>>j&1]
        M=X.permute(*(keep+rest+[n])).reshape(d**len(keep),-1)
        G=M@M.conj().T if M.shape[0]<=M.shape[1] else M.conj().T@M
        f.append((G.abs()**2).sum())
    return torch.stack(f)
def run(n,d,m,rank=2,starts=10,seed=0):
    rng=np.random.default_rng(seed); D=d**n; best=1e9
    sizes=[bin(R).count('1') for R in range(2**n)]
    H=torch.tensor([[(-1)**bin(R&T).count('1') for R in range(2**n)] for T in range(2**n)],dtype=torch.float64)/2**n
    for s in range(starts):
        x0=rng.standard_normal(2*D*rank)
        def f(x):
            xt=torch.tensor(x,requires_grad=True); V=torch.complex(xt[:D*rank],xt[D*rank:]).reshape(D,rank)
            fv=fvec(V,n,d); fv=fv/fv[0]
            a=[fv[[R for R in range(2**n) if sizes[R]==k]].mean() for k in range(n+1)]
            p=H@fv; norm=p[1:].sum()
            val=(a[m+2]-2*a[m+1]+a[m])/norm; val.backward(); return val.item(), xt.grad.numpy()
        r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
    return best
if __name__=='__main__':
    n,d,rank=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    for m in range(n-1):
        print(f'n={n} d={d} rank={rank} m={m}: min Delta^2 a_m/mass = {run(n,d,m,rank):.3e}',flush=True)
