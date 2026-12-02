# T1-general: triangle along SVD of M = Omega0 - I_c (x) Tr_c Omega0 (operator on c(x)A).
# bound = sum_{S'!=0}|z^in(u0,u1,v0,v1)| + t sum_i sig_i sum_{S'} |z^in(Q_i,u1,P_i,v1)|  vs RHS_n
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); th=sys.argv[3]; starts=int(sys.argv[4]); seed=int(sys.argv[5])
rng=np.random.default_rng(seed); D=3**n; nA=n-1; DA=3**nA
if name=='rand':
    g=np.random.default_rng(seed+100)
    u0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD)); v0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD))
else:
    u0,v0=get(name,n)
Al=peel(u0,nA); Be=peel(v0,nA)
Om=torch.outer(v0,u0.conj())
Omp=sum(torch.outer(Be[j],Al[j].conj()) for j in range(3))
M=Om-torch.kron(torch.eye(3,dtype=CD),Omp)
Uu,sig,Vh=torch.linalg.svd(M)
keep=[i for i in range(len(sig)) if sig[i]>1e-12]
Ps=[peel(Uu[:,i],nA) for i in keep]; Qs=[peel(Vh[i].conj(),nA) for i in keep]; sg=[sig[i].item() for i in keep]
print('singular values',np.round(sg,4))
def fam(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*u0+s*unit(u1-torch.vdot(u0,u1)*u0); v1=c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
    return u1,v1
def f(x):
    u1,v1=fam(x); U=peel(u1,nA); V=peel(v1,nA)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    b=sabs(zin(Al,U,Be,V,nA)[1:]).sum()
    for P,Q,s_ in zip(Ps,Qs,sg):
        b=b+t*s_*sabs(zin(Q,U,P,V,nA)).sum()
    return (rhs-b)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D),iters=300)
    best=min(best,val)
print(name,n,'th',th,'T1gen min rel slack %.3e'%best,flush=True)
