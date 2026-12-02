# Adversarial AMAH_2 (d=3). usage: t1_adv.py t K starts seed mode
#  t = 'zero' gives the t->0 endpoint AMAH_2(0) (weights 1,1,0; D-coeff 1)
#  modes: free | orth (u^k perp u0, v^k perp v0) | bell | bell2 | prodov (product anchors, overlap 0.5 at both sites)
#         | ent (anchors with fixed Schmidt spectrum (0.8,0.5,..)) 
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
targ=sys.argv[1]; K=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
mode=sys.argv[5] if len(sys.argv)>5 else 'free'
TH=tuple(float(x) for x in sys.argv[6].split(',')) if len(sys.argv)>6 else None
d=3; D=d*d
if targ=='zero': w=torch.tensor([1.,1.,0.]); kap=1.0
else:
    t=float(eval(targ)); w=torch.tensor([t,t,t*t]); kap=t
def nrm(m): return m/torch.sqrt(vd(m,m).real)
E=lambda i,j: torch.zeros(d,d,dtype=CD).index_put_((torch.tensor(i),torch.tensor(j)),torch.tensor(1.+0j))
fixed=None
if mode=='bell': fixed=(nrm(E(0,0)+E(1,1)),nrm(E(0,1)+E(1,0)))
if mode=='bell2': fixed=(nrm(E(0,0)+E(1,1)),nrm(E(0,0)+E(1,1)))
if mode=='bell3': fixed=(nrm(E(0,0)+E(1,1)+E(2,2)),nrm(E(0,1)+E(1,2)+E(2,0)))
if mode=='prodov':
    a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([0.5,np.sqrt(0.75),0],dtype=CD)
    fixed=(torch.outer(a,a),torch.outer(b,b))
if mode=='ent':
    fixed=(nrm(0.8*E(0,0)+0.5*E(1,1)+0.2*E(2,2)), nrm(0.7*E(0,1)+0.6*E(1,0)+0.3*E(2,2)+0.4*E(0,0)))
def unpack(x):
    if fixed is None:
        u0=nrm(cm(x[:2*D],d)); v0=nrm(cm(x[2*D:4*D],d))
    else: u0,v0=fixed
    o=4*D
    Us=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)]); o+=2*D*K
    Vs=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)])
    if TH is not None:
        Up=torch.stack([u-vd(u0,u)*u0 for u in Us]); Vp=torch.stack([v-vd(v0,v)*v0 for v in Vs])
        a=torch.stack([vd(u0,u) for u in Us]); b=torch.stack([vd(v0,v) for v in Vs])
        a=a/torch.sqrt((a.abs()**2).sum()); b=b/torch.sqrt((b.abs()**2).sum())
        Up=Up/torch.sqrt(sum(vd(u,u).real for u in Up)); Vp=Vp/torch.sqrt(sum(vd(v,v).real for v in Vp))
        Us=torch.stack([np.cos(TH[0])*a[k]*u0+np.sin(TH[0])*Up[k] for k in range(K)])
        Vs=torch.stack([np.cos(TH[1])*b[k]*v0+np.sin(TH[1])*Vp[k] for k in range(K)])
    s=torch.sqrt(sum(vd(u,u).real for u in Us)); s2=torch.sqrt(sum(vd(v,v).real for v in Vs))
    return u0,v0,Us/s,Vs/s2
def parts(x):
    u0,v0,Us,Vs=unpack(x)
    lhs=sum((w*sabs(zeta(u0,Us[k],v0,Vs[k]))).sum() for k in range(K))
    e0=(w*Evec(u0[None],v0[None])).sum(); E1=(w*Evec(Us,Vs)).sum()
    DU=wedge2sum(u0,Us); DV=wedge2sum(v0,Vs)
    rhs=kap*torch.sqrt(torch.clamp(DU*DV,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    return lhs,rhs,DU,DV,e0,E1
def f(x):
    lhs,rhs,*_=parts(x); return (rhs-lhs)/rhs
best=9; bx=None
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*K),iters=500)
    if val<best: best=val; bx=x
print('t',targ,'K',K,'mode',mode,'starts',starts,'min rel slack %.3e'%best)
lhs,rhs,DU,DV,e0,E1=parts(bx)
print('  at min: lhs %.6f rhs %.6f DU %.4f DV %.4f e0 %.4f E1 %.4f'%(lhs,rhs,DU,DV,e0,E1))
torch.save(bx,'/home/user/MAJOR/lemma/agentAMAH2/adv_%s_%d_%s.pt'%(targ.replace('/','_'),K,mode))
