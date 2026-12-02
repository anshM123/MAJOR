"""Adversarial minimisation of scale-free ratios of linear pattern functionals over rank-2 PSD C.
functional F(C) = sum_k a_k P_k ; report min of F(C)/ (Tr C)^2 and ratio search min F/(P_2+P_3+..)"""
import sys; sys.path.insert(0,'.')
import numpy as np, torch, math, itertools
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
def patterns(V,n,d):
    # V: (d^n, 2) complex; returns P_k (k=0..n) via f(R) and Walsh
    X=V.reshape((d,)*n+(2,)); f=[]
    for R in range(2**n):
        keep=[j for j in range(n) if R>>j&1]; rest=[j for j in range(n) if not R>>j&1]
        M=X.permute(*(keep+rest+[n])).reshape(d**len(keep),-1)
        G=M@M.conj().T if M.shape[0]<=M.shape[1] else M.conj().T@M
        f.append((G.abs()**2).sum())
    f=torch.stack(f)
    P=torch.zeros(n+1)
    sizes=[bin(T).count('1') for T in range(2**n)]
    H=torch.tensor([[(-1)**bin(R&T).count('1') for R in range(2**n)] for T in range(2**n)],dtype=torch.float64)/2**n
    p=H@f
    return torch.stack([p[[i for i in range(2**n) if sizes[i]==k]].sum() for k in range(n+1)])
def run(n,d,a,starts=20,seed=0,norm='scale'):
    rng=np.random.default_rng(seed); a=torch.tensor(a,dtype=torch.float64); best=(1e9,None)
    D=d**n
    for s in range(starts):
        x0=rng.standard_normal(4*D)
        if s%4==1: # near GHZ
            v=np.zeros((D,2),complex); v[0,0]=1; v[-1 if d==2 else sum(d**j for j in range(n)),1]=1
            x0=0.3*x0+np.r_[v.real.ravel(),v.imag.ravel()]
        def f(x):
            xt=torch.tensor(x,requires_grad=True)
            V=torch.complex(xt[:2*D],xt[2*D:]).reshape(D,2)
            P=patterns(V,n,d); val=(a*P).sum()/P[1:].sum()   # scale-free: normalise by mass off T=empty
            val.backward(); return val.item(), xt.grad.numpy()
        r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':4000})
        if r.fun<best[0]: best=(r.fun,r.x)
    return best
if __name__=='__main__':
    n,d=int(sys.argv[1]),int(sys.argv[2]); m=int(sys.argv[3]) if len(sys.argv)>3 else 2
    a=[(-1)**k*math.comb(k,m) for k in range(n+1)]
    v,x=run(n,d,a,starts=int(sys.argv[4]) if len(sys.argv)>4 else 16)
    print(f'GS^({m}) n={n} d={d} coeffs={a} min F/sum_(k>=1)P_k = {v:.3e}',flush=True)
