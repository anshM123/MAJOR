# Product anchors: test the sufficient BILINEAR inequality (block positivity)
#   t^2 RR(u) SS(v) <= t^2 A(u)B(v) + e0 E(u,v)   for all u,v,
# with RR = sum_m c_m lam_m <g_m|.|g_m>, SS = sum_m c_m/lam_m <h_m|.|h_m>  (CS-merged T1).
# If it holds for some lam, then T1 <= RHS for all (R,S) [bilinear => holds for mixed], hence FD_2 / AMAH_2.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
from scipy.optimize import minimize as smin
t=float(eval(sys.argv[1])); c1=float(sys.argv[2]); c2=float(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
w3=torch.tensor([t,t,t*t])
def site(c):
    s=np.sqrt(1-c*c)
    a=torch.tensor([1,0,0],dtype=CD); e=torch.tensor([0,1,0],dtype=CD); f=torch.tensor([0,0,1],dtype=CD)
    return a,e,f,c*a+s*e,s*a-c*e,s
a,e,f,b,be,s1=site(c1); a2,e2,f2,b2,be2,s2=site(c2)
k=torch.kron
gs=[k(be,a2),k(f,a2),k(a,be2),k(a,f2),k(be,be2),k(be,f2),k(f,be2),k(f,f2)]   # R side
hs=[k(e,b2),k(f,b2),k(b,e2),k(b,f2),k(e,e2),k(e,f2),k(f,e2),k(f,f2)]         # S side
cs=[1,c1,1,c2,t,t*c2,t*c1,t*c1*c2]
u0=k(a,a2); v0=k(b,b2)
e0=(w3*Evec(u0.reshape(3,3)[None],v0.reshape(3,3)[None])).sum().item()
def inner(lam,starts=6,ret=False):
    lam_t=torch.tensor(lam)
    def g(x):
        u=torch.complex(x[:9],x[9:18]); v=torch.complex(x[18:27],x[27:36])
        u=u/torch.linalg.norm(u); v=v/torch.linalg.norm(v)
        RR=sum(cs[m]*lam_t[m]*torch.vdot(gs[m],u).abs()**2 for m in range(8))
        SS=sum(cs[m]/lam_t[m]*torch.vdot(hs[m],v).abs()**2 for m in range(8))
        A=1-torch.vdot(u0,u).abs()**2; B=1-torch.vdot(v0,v).abs()**2
        E=(w3*Evec(u.reshape(3,3)[None],v.reshape(3,3)[None])).sum()
        return t*t*A*B+e0*E-t*t*RR*SS
    best=9
    for s in range(starts):
        val,_=minimize(g,rng.standard_normal(36),iters=200); best=min(best,val)
    return best
lam0=np.ones(8)
print('lam=1: inner min',inner(lam0))
res=smin(lambda ll: -inner(np.exp(ll),4),np.zeros(8),method='Nelder-Mead',options={'maxiter':150,'xatol':1e-3,'fatol':1e-6})
print('optimized lam',np.round(np.exp(res.x),3),'inner min',inner(np.exp(res.x),12))
