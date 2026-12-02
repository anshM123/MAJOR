import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
n=2; D=9; nA=1; th=0.6
u0,v0=get('phi_00',n); Al=peel(u0,nA); be=peel(v0,nA)[0]
rng=np.random.default_rng(5)
def fam(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:]); c=np.cos(th); s=np.sin(th)
    return c*u0+s*unit(u1-torch.vdot(u0,u1)*u0), c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
def parts(x):
    u1,v1=fam(x); U=peel(u1,nA); V=peel(v1,nA)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    orth=sum(zA(Al[j],U[j],be,V[0],nA) for j in [1,2]); spec=sum(zA(Al[0],U[k],be,V[k],nA) for k in [1,2])
    return rhs,zs,orth,spec,U,V
def f(x):
    rhs,zs,orth,spec,U,V=parts(x)
    N=zs[1:2]
    b=sabs(zs[1:2]).sum()+t*sabs(orth).sum()+t*sabs(spec).sum()
    return (rhs-b)/rhs
best=9
for s in range(6):
    val,x=minimize(f,rng.standard_normal(4*D),iters=400)
    if val<best: best=val;bx=x
rhs,zs,orth,spec,U,V=parts(bx)
np.set_printoptions(precision=4,suppress=True)
print('rel',best,'rhs',rhs.item(),'true LHS',sabs(zs).sum().item())
print('zs (A, c, cA)',zs.detach().numpy())
print('orth',orth.detach().numpy(),'spec',spec.detach().numpy())
ph=lambda M: (M*torch.exp(-1j*torch.angle(M.reshape(-1)[M.reshape(-1).abs().argmax()]))).detach().numpy()
print('U\n',ph(U)); print('V\n',ph(V))
