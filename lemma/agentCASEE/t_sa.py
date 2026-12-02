# c-site sym/antisym split: z_S' = Ns+Na, z_S'c = 2t Na. bound = sum_{S'!=0}(|Ns|+|Na|) + 2t sum_{S'}|Na|
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
name=sys.argv[1]; n=int(sys.argv[2]); th=sys.argv[3]; starts=int(sys.argv[4]); seed=int(sys.argv[5])
rng=np.random.default_rng(seed); D=3**n; nA=n-1; DA=3**nA; m=2**nA
if name=='free4':
    pass
elif name.startswith('mix'):
    _,w,g=name.split(':'); u0,v0=mix(float(g),n,w,seed)
elif name=='rand':
    g=np.random.default_rng(seed+100)
    u0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD)); v0=unit(torch.tensor(g.standard_normal(D)+1j*g.standard_normal(D),dtype=CD))
else: u0,v0=get(name,n)
def f(x):
    global u0,v0
    if name=='free4':
        a0=cvec(x[4*D:6*D]); b0=cvec(x[6*D:8*D])
    else: a0,b0=u0,v0
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:4*D])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*a0+s*unit(u1-torch.vdot(a0,u1)*a0); v1=c*b0+s*unit(v1-torch.vdot(b0,v1)*b0)
    rhs,zs=ah_rhs(a0,u1,b0,v1,n)
    Na=zs[m:]/(2*t); Ns=torch.cat([zs[:1]*0+0,zs[1:m]])-Na*torch.tensor([0]+[1]*(m-1),dtype=CD)
    # z_S' (S'!=0) = Ns+Na
    b=sabs(zs[1:m]-Na[1:]).sum()+sabs(Na[1:]).sum()+2*t*sabs(Na).sum()
    return (rhs-b)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=300); best=min(best,val)
print(name,n,'th',th,'SA split min rel %.3e'%best,flush=True)
