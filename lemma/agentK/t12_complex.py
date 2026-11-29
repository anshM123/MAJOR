"""complex rank-2 version: min over Y = U V^dag (rank 2) on (C^3)^n (x) C^2_open of <<Y|W^n (x) sigma_g|Y>>."""
import numpy as np, klib, sys
from scipy.optimize import minimize
def sig_apply(Y, m):
    # Y as (m,2,m,2): open-site channels on (row a, col b): trace weight 0, antisym g, traceless sym 1
    Yt=Y.reshape(m,2,m,2)
    T=np.einsum('iaja->ij',Yt)
    P0=np.einsum('ab,ij->iajb',np.eye(2),T)/2
    P1=(Yt-np.transpose(Yt,(0,3,2,1)))/2
    P2=(Yt+np.transpose(Yt,(0,3,2,1)))/2-P0
    return P0,P1,P2
def val(Y,dims,g):
    m=int(np.prod(dims)); P0,P1,P2=sig_apply(Y,m)
    tot=0
    for w,P in [(g,P1),(1.0,P2)]:
        Pm=np.transpose(P,(1,3,0,2)).reshape(4,m,m)   # (ab) x old ops
        for k in range(4): tot+=w*np.real(np.vdot(Pm[k],klib.Bmix(Pm[k],dims)))
    return tot
def run(dims,g,rng,starts=6):
    m=int(np.prod(dims)); M=2*m
    def f(p):
        U=(p[:2*M]+1j*p[2*M:4*M]).reshape(M,2); V=(p[4*M:6*M]+1j*p[6*M:]).reshape(M,2)
        Y=U@V.conj().T; return val(Y,dims,g)/np.linalg.norm(Y)**2
    best=np.inf
    for s in range(starts):
        r=minimize(f,rng.standard_normal(8*M),method='L-BFGS-B',options={'maxiter':4000})
        best=min(best,r.fun)
    return best
rng=np.random.default_rng(5)
for dims in [[3],[3,3],[3,2]]:
    for g in [1.9,2.01,2.1,2.5,3.0]:
        print(dims,g,run(dims,g,rng),flush=True)
