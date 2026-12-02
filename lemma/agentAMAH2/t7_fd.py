# FD_2 (strongest mixed form): sum_S ||S^{1/2} Z_S R^{1/2}||_1 <= t sqrt(Tr P0 R Tr Q0 S) + sqrt(e0 Tr[Et (R(x)S)])
# R = G G^*, S = H H^* (9x9, rank r). Z_S built from z_S(u0,e_i,v0,e_j).
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
t=float(eval(sys.argv[1])); r=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
anch=sys.argv[5] if len(sys.argv)>5 else 'free'
d=3; D=9; w=torch.tensor([t,t,t*t])
basis=[torch.zeros(D,dtype=CD).index_put_((torch.tensor(i),),torch.tensor(1+0j)).reshape(3,3) for i in range(D)]
def nrm(m): return m/torch.sqrt(vd(m,m).real)
def Zmats(u0,v0):
    Z=torch.zeros(3,D,D,dtype=CD)
    rows=[]
    for j in range(D):
        cols=[zeta(u0,basis[i],v0,basis[j]) for i in range(D)]
        rows.append(torch.stack(cols,1))  # (3,D)
    return torch.stack(rows,1)*w[:,None,None]  # (3, D(j), D(i))
def psqrt(M):
    ev,U=torch.linalg.eigh(M); return (U*torch.sqrt(torch.clamp(ev,min=0)+1e-18))@U.conj().T
def parts(x):
    if anch=='free':
        u0=nrm(cm(x[:2*D],d)); v0=nrm(cm(x[2*D:4*D],d))
    else:
        a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([0.5,np.sqrt(.75),0],dtype=CD)
        u0=torch.outer(a,a); v0=torch.outer(b,b)
    o=4*D
    G=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(D,r); o+=2*D*r
    H=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(D,r)
    G=G/torch.linalg.norm(G); H=H/torch.linalg.norm(H)
    R=G@G.conj().T; S=H@H.conj().T
    Z=Zmats(u0,v0); Rh=psqrt(R); Sh=psqrt(S)
    lhs=sum(torch.linalg.svdvals(Sh@Z[s]@Rh).sum() for s in range(3))
    uv=u0.reshape(-1); vv=v0.reshape(-1)
    a=torch.trace(R).real-torch.vdot(uv,R@uv).real; b=torch.trace(S).real-torch.vdot(vv,S@vv).real
    Us=torch.stack([G[:,k].reshape(3,3) for k in range(r)]); Vs=torch.stack([H[:,k].reshape(3,3) for k in range(r)])
    e0=(w*Evec(u0[None],v0[None])).sum(); E1=(w*Evec(Us,Vs)).sum()
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    return lhs,rhs
def f(x):
    l,rr=parts(x); return (rr-l)/rr
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*r),iters=300); best=min(best,val)
    print(' start',s,'%.3e'%val,flush=True)
print('FD2 t',sys.argv[1],'rank',r,'anch',anch,'min rel slack %.3e'%best)
