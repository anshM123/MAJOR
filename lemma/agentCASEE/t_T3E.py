# one-sided (E): v0=|0>beta. Test the triangle split of the c-sector into orth part and spectator part.
# C = z^in(u0,P_perp u1,beta,v_0) - sum_{k>=1} z(alpha_0,u_k,beta,v_k)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); th=sys.argv[3]; starts=int(sys.argv[4]); seed=int(sys.argv[5])
rng=np.random.default_rng(seed); D=3**n; nA=n-1; DA=3**nA
if name.startswith("mix"):
    _,w,g=name.split(":"); u0,v0=mix(float(g),n,w,seed)
elif name=="rand1":
    g=np.random.default_rng(seed+100)
    u0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD))
    be=unit(torch.tensor(g.standard_normal(DA)+1j*g.standard_normal(DA),dtype=CD)); v0=torch.cat([be,torch.zeros(2*DA,dtype=CD)])
else:
    u0,v0=get(name,n)
Al=peel(u0,nA); Be=peel(v0,nA); be=Be[0]
assert Be[1:].abs().max()<1e-12
def fam(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*u0+s*unit(u1-torch.vdot(u0,u1)*u0); v1=c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
    return u1,v1
def f(x):
    u1,v1=fam(x); U=peel(u1,nA); V=peel(v1,nA)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    N=sum(zA(Al[j],U[j],be,V[0],nA) for j in range(3))
    orth=sum(zA(Al[j],U[j],be,V[0],nA) for j in [1,2]); spec=sum(zA(Al[0],U[k],be,V[k],nA) for k in [1,2])
    b=sabs(N[1:]).sum()+t*sabs(orth).sum()+t*sabs(spec).sum()
    return (rhs-b)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D),iters=300)
    best=min(best,val)
print(name,n,'th',th,'T3E split min rel slack %.3e'%best,flush=True)
