# Joint adaptive-decomposition chain for one-sided case (E) (v0=|0>beta), n sites, peel c=site 0.
# X-paired c-members Phi_k = alpha_k(x)v_0 - alpha_0(x)v_k split as sum_r a_r(x)y_r with G_k in GL(2) (config-dependent),
# all members put in ONE matrix-anchor AMAH family (anchor u0 with inert c-ancilla, beta), sliced RHS; empties by triangle.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); th=sys.argv[3]; starts=int(sys.argv[4]); seed=int(sys.argv[5])
rng=np.random.default_rng(seed); D=3**n; nA=n-1; DA=3**nA
if name.startswith('mix'):
    _,w,g=name.split(':'); u0,v0=mix(float(g),n,w,seed)
else: u0,v0=get(name,n)
Al=peel(u0,nA); be=peel(v0,nA)[0]
def fam(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*u0+s*unit(u1-torch.vdot(u0,u1)*u0); v1=c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
    return u1,v1
def chain(U,V,Gs):
    members=[(U,V[0])]   # (X slices (3,DA), Y)
    empt=0
    for k in [1,2]:
        G=Gs[k-1]; Gi=torch.linalg.inv(G)
        Y0=torch.stack([V[0],V[k]],1); Yr=Y0@Gi.T
        for r in range(2):
            X=torch.zeros(3,DA,dtype=CD)
            X=X.index_put((torch.tensor(k),),G[0,r].conj()*U[k]).index_put((torch.tensor(0),),-G[1,r].conj()*U[k])
            members.append((np.sqrt(t)*X,np.sqrt(t)*Yr[:,r]))
            ar=G[0,r]*Al[k]-G[1,r]*Al[0]
            empt=empt+t*(torch.vdot(ar,U[k])*torch.vdot(Yr[:,r],be)).abs()
    psi=sum(wed2(be,Y) for X,Y in members)
    b=0
    for f in range(3):
        phi=sum(wed2(Al[f],X[f]) for X,Y in members)
        Ef=sum(eA(X[f],Y2,nA) for X,_ in members for _,Y2 in members)
        b=b+t*torch.sqrt(phi*psi+1e-30)+torch.sqrt(eA(Al[f],be,nA)*Ef+1e-30)
    return b+empt
def inner(U,V,G0=None):
    U=U.detach(); V=V.detach()
    def fG(y):
        Gs=[torch.complex(y[8*i:8*i+4],y[8*i+4:8*i+8]).reshape(2,2) for i in range(2)]
        return chain(U,V,Gs)
    best=(9e9,None)
    inits=[np.concatenate([np.array([1,0,0,1,0,0,0,0.]),np.array([1,0,0,1,0,0,0,0.])])]+[rng.standard_normal(16) for _ in range(3)]
    if G0 is not None: inits=[G0]+inits
    for y0 in inits:
        val,y=minimize(fG,y0,iters=150)
        if val<best[0]: best=(val,y)
    return best[1]
Gcache=[None]
def f(x):
    u1,v1=fam(x); U=peel(u1,nA); V=peel(v1,nA)
    y=inner(U,V,Gcache[0]); Gcache[0]=y.numpy()
    Gs=[torch.complex(y[8*i:8*i+4],y[8*i+4:8*i+8]).reshape(2,2) for i in range(2)]
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    return (rhs-chain(U,V,Gs))/rhs
best=9
for s in range(starts):
    Gcache[0]=None
    val,x=minimize(f,rng.standard_normal(4*D),iters=60)
    best=min(best,val); print(' start',s,'%.3e'%val,flush=True)
print(name,n,'th',th,'ADAPTIVE joint chain min rel %.3e'%best,flush=True)
