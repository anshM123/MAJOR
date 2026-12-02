# adversarial AH_n and AMAH_n (K members) for fixed case-(E) anchors; fixed overlap angle th (or free)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); K=int(sys.argv[3]); th=sys.argv[4]; starts=int(sys.argv[5]); seed=int(sys.argv[6])
rng=np.random.default_rng(seed); D=3**n
u0,v0=get(name,n)
def fam(x):
    U=cmat(x[:2*K*D],(K,D)); V=cmat(x[2*K*D:],(K,D))
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        U=U-torch.outer(U@u0.conj(),u0); V=V-torch.outer(V@v0.conj(),v0)
        U=torch.stack([c*u0+s*unit(U[k]) for k in range(K)]); V=torch.stack([c*v0+s*unit(V[k]) for k in range(K)])
        w=torch.tensor(np.abs(np.cos(np.arange(K)+1.0)),dtype=torch.float64)  # unequal fixed weights
        U=U*w[:,None].to(CD); V=V*w[:,None].to(CD)
    return U,V
def f(x):
    U,V=fam(x); r=amah_rhs(u0,v0,U,V,n); return (r-amah_lhs(u0,v0,U,V,n))/r
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*K*D),iters=400)
    best=min(best,val)
print(name,n,'K',K,'th',th,'min rel slack %.3e'%best,flush=True)
