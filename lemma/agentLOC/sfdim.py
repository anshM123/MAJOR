"""local dimension of the qubit spin-flip slice variety E_q = {(x1^x2) sy^n : pair traces 0} near a point"""
import numpy as np, itertools, sys
from points import spinflip_C, random_spinflip
from loclib import onex
def Fmap(p,n):
    N=2**n; x1=p[:N]+1j*p[N:2*N]; x2=p[2*N:3*N]+1j*p[3*N:]
    C=spinflip_C(x1,x2,n); T=C.reshape((2,)*2*n); res=[]
    for i,j in itertools.combinations(range(n),2):
        t=np.trace(np.trace(T,axis1=j,axis2=j+n),axis1=i,axis2=i+n-1).ravel(); res+=[t.real,t.imag]
    return np.concatenate(res)
def jac(p,n,h=1e-7):
    r=Fmap(p,n); J=np.zeros((len(r),len(p)))
    for a in range(len(p)):
        dp=np.zeros(len(p)); dp[a]=h; J[:,a]=(Fmap(p+dp,n)-Fmap(p-dp,n))/(2*h)
    return J
def tandim(p,n):
    J=jac(p,n); s=np.linalg.svd(J,compute_uv=False); rk=int(np.sum(s>1e-6*s[0]))
    return len(p)-6-rk, rk
def onex_q(u,w):
    n=len(u); N=2**n
    e=[np.zeros(N) for i in range(n)]
    for i in range(n): e[i][int(''.join('1' if j==i else '0' for j in range(n)),2)]=1
    x1=sum(u[i]*e[i] for i in range(n)); x2=sum(w[i]*e[i] for i in range(n))
    return np.concatenate([x1,0*x1,x2,0*x2])
n=int(sys.argv[1]); rng=np.random.default_rng(0)
Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
p0=onex_q(Q[:,0],Q[:,1])
print('onex: residual',np.linalg.norm(Fmap(p0,n)),'tangent dim (Zariski, C-space)',tandim(p0,n))
for eps in [1e-3,1e-2,1e-1]:
    x1,x2,res=random_spinflip(n,1,start=p0+eps*rng.standard_normal(len(p0)))
    p=np.concatenate([x1.real,x1.imag,x2.real,x2.imag])
    print(' nearby variety point eps',eps,'res',res,'dist',np.linalg.norm(p-p0*np.linalg.norm(p)/np.linalg.norm(p0)),'tandim',tandim(p,n))
for s in range(3):
    x1,x2,res=random_spinflip(n,10+s); p=np.concatenate([x1.real,x1.imag,x2.real,x2.imag])
    print(' random variety point res',res,'tandim',tandim(p,n))
