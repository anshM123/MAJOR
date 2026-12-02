# Adversarial test of family-P1 (FP1) at site A, d=3x3:
#  sum_k |zeta_A(k)| <= sqrt(sum_k DA(u0,u^k)^2) sqrt(sum_k DA(v0,v^k)^2) + sqrt(E^A_0 * sum_kl E^A(u^k,v^l))
# usage: t2_fp1.py K starts seed [swap]   (swap: u^1=v^2, u^2=v^1 structure, K=2)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); swap=len(sys.argv)>4
d=3; D=d*d
def nrm(m): return m/torch.sqrt(vd(m,m).real)
def DA2(u0,u):
    return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fB(u0,u,u0,u).real-fA(u0,u,u0,u).real)
def unpack(x):
    u0=nrm(cm(x[:2*D],d)); v0=nrm(cm(x[2*D:4*D],d)); o=4*D
    Us=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)]); o+=2*D*K
    Vs=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)])
    if swap: Vs=torch.stack([Us[1],Us[0]])
    s=torch.sqrt(sum(vd(u,u).real for u in Us)); s2=torch.sqrt(sum(vd(v,v).real for v in Vs))
    return u0,v0,Us/s,Vs/s2
def parts(x):
    u0,v0,Us,Vs=unpack(x)
    lhs=sum(sabs(zeta(u0,Us[k],v0,Vs[k])[0]) for k in range(K))
    e0=Evec(u0[None],v0[None])[0]; E1=Evec(Us,Vs)[0]
    a=sum(DA2(u0,u) for u in Us); b=sum(DA2(v0,v) for v in Vs)
    rhs=torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    return lhs,rhs,a,b,e0,E1
def f(x):
    lhs,rhs,*_=parts(x); return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*K),iters=500)
    if val<best: best=val; bx=x
print('FP1 K',K,'swap',swap,'starts',starts,'min rel slack %.3e'%best)
print('  at min: lhs %.5f rhs %.5f a %.4f b %.4f e0 %.4f E1 %.4f'%tuple(float(v) for v in parts(bx)))
