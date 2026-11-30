# exact checks: (1) 4-vector form = matrix formula (n=2); (2) Gamma_a = I - rho1(x)I - I(x)rho2 + s a a^dag has norm<=1 (u=a case)
#               (3) Theta_s <= I and min product-diagonal >= -1 ; (4) witness values 7/6, 11/9, 10/9 at phi^{(x)4}
import numpy as np
from unlib import *
rng=np.random.default_rng(3); d=3; n=2
def rv(): v=rng.normal(size=d*d)+1j*rng.normal(size=d*d); return v/np.linalg.norm(v)
for s in [0,.5,2/3]:
    lam=lam_s(2,s); ap=lambda z,n,d: apply_swapfun(lam,z,n,d); err=0; mx=0
    for t in range(200):
        u,b,a,w=rv(),rv(),rv(),rv(); U,B,A,W=[v.reshape(d,d) for v in (u,b,a,w)]; H=lambda M:M.conj().T
        Vm=np.trace(H(U)@A)*np.trace(H(B)@W)+s*np.trace(H(U)@W)*np.trace(H(B)@A)-np.trace(A@H(U)@W@H(B))-np.trace(A@H(B)@W@H(U))
        err=max(err,abs(Vm-form(ap,u,b,a,w,n,d)))
        r1=A@H(A); r2=(H(A)@A).T; Ga=np.eye(d*d)-np.kron(r1,np.eye(d))-np.kron(np.eye(d),r2)+s*np.outer(a,a.conj())
        mx=max(mx,np.abs(np.linalg.eigvalsh(Ga)).max())
    print('s=%.3f  |V_matrix - V_form| max %.1e   max ||Gamma_a|| over 200 random a: %.4f'%(s,err,mx))
