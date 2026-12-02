# Test the "multi-form Wootters" decomposition claim needed for family-P1 at d_A=2:
#  for rho = W W^* on C^2 (x) C^{1+K} (rank r), is there a decomposition rho = sum_s x_s x_s^*
#  with sum_s sqrt(Q(x_s)) <= sqrt(Q(rho)) ?   Q(x) = sum_k |a0 ^ ak|^2,  x=(a0,...,aK), ai in C^2
#  Q(rho) = Tr[(P^a_A (x) Pi_L)(rho (x) rho)], Pi_L = sum_k |chi_k><chi_k|, chi_k=(|0k>-|k0>)/sqrt2
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
K=int(sys.argv[1]); r=int(sys.argv[2]); m=int(sys.argv[3]); trials=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
L=K+1
def Qpure(X):  # X: (..., L, 2) rows a_i
    a0=X[...,0,:]; w=a0[...,None,0]*X[...,1:,1]-a0[...,None,1]*X[...,1:,0]
    return (w.abs()**2).sum(-1)
def Qmixed(W):  # W: (r, L, 2) columns w_i ; Q(rho)=sum_k ||tau_k||_F^2, tau_k[i,j]= c_k(w_i,w_j) polarized
    a0=W[:,0,:]
    # polarized c_k(x,y) = 1/2 (x0^yk + y0^xk)
    def wedge(p,q): return p[...,0]*q[...,1]-p[...,1]*q[...,0]
    tot=0
    for k in range(1,L):
        ak=W[:,k,:]
        T=0.5*(wedge(a0[:,None,:],ak[None,:,:])+wedge(a0[None,:,:],ak[:,None,:]))
        tot=tot+(T.abs()**2).sum()
    return tot
worst=-9
for tr in range(trials):
    W=torch.tensor(rng.standard_normal((r,L,2))+1j*rng.standard_normal((r,L,2)))
    Qr=Qmixed(W).item()
    # sanity: rank-one consistency
    def obj(p):
        A=torch.complex(p[:m*r],p[m*r:]).reshape(m,r)
        Q_,R_=torch.linalg.qr(A)  # isometry m x r
        X=torch.einsum('si,ilj->slj',Q_,W)
        return torch.sqrt(Qpure(X)+1e-30).sum()
    best=1e9
    for st in range(6):
        p=torch.tensor(rng.standard_normal(2*m*r),requires_grad=True)
        opt=torch.optim.LBFGS([p],max_iter=400,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            opt.zero_grad(); v=obj(p); v.backward(); return v
        try: opt.step(cl)
        except Exception: pass
        best=min(best,obj(p).item())
    ratio=best/np.sqrt(Qr)
    worst=max(worst,ratio)
    print('trial',tr,'min sum sqrtQ / sqrtQ(rho) = %.5f'%ratio,flush=True)
print('K',K,'r',r,'m',m,'worst ratio',worst)
