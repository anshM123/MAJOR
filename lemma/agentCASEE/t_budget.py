# Viability of "non-c sectors by AH^in_{n-1} with sliced D": R = RHS - t*DelU*DelV - sqrt(eps0 eps1) vs t*sum_{S'}|C_S'|
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); th=sys.argv[3]; starts=int(sys.argv[4]); seed=int(sys.argv[5])
rng=np.random.default_rng(seed); D=3**n; nA=n-1; DA=3**nA
if name.startswith('mix'):
    _,w,g=name.split(':'); u0,v0=mix(float(g),n,w,seed)
elif name=='rand':
    g=np.random.default_rng(seed+100)
    u0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD)); v0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD))
else: u0,v0=get(name,n)
def schmidt_basis(u):
    M=peel(u,nA)  # (3,DA)
    Uu,s,Vh=torch.linalg.svd(M)
    return Uu.conj().T   # rows = new letters: new slice_k = sum_j conj? -> apply to vectors as Ub @ M
Bu=schmidt_basis(u0); Bv=schmidt_basis(v0)
def sl(B,x): return B@peel(x,nA)
def fam(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*u0+s*unit(u1-torch.vdot(u0,u1)*u0); v1=c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
    return u1,v1
def f(x):
    u1,v1=fam(x)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    Al=sl(Bu,u0); U=sl(Bu,u1); Be=sl(Bv,v0); V=sl(Bv,v1)
    dU=sum(torch.sqrt(wed2(Al[k],U[k])+1e-30) for k in range(3)); dV=sum(torch.sqrt(wed2(Be[k],V[k])+1e-30) for k in range(3))
    e0i=ein(Al,Be,nA); e1i=ein(U,V,nA)
    R=rhs-t*dU*dV-torch.sqrt(e0i*e1i+1e-30)
    m=2**nA
    cpart=sabs(zs[m:]).sum()
    return (R-cpart)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D),iters=300); best=min(best,val)
print(name,n,'th',th,'budget min rel %.3e'%best,flush=True)
