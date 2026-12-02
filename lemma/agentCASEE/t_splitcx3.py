# corner family at n sites: u0 = g|0^n>+s|1^n>, v0=|0^n>, u1=u0, v1=a|0^n>+b|1^n>; orth/spec split of c-sector (c=site 0)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
def run(n,g):
    nA=n-1; s=np.sqrt(1-g*g); u0=g*kv([0]*n)+s*kv([1]*n); v0=kv([0]*n)
    Al=peel(u0,nA); be=peel(v0,nA)[0]; worst=(9,)
    for c in np.linspace(-6,6,1201):
        a=c*g
        if abs(a)>=1: continue
        v1=a*kv([0]*n)+np.sqrt(1-a*a)*kv([1]*n); u1=u0
        U=peel(u1,nA); V=peel(v1,nA)
        rhs,zs=ah_rhs(u0,u1,v0,v1,n); m=2**nA
        orth=sum(zA(Al[j],U[j],be,V[0],nA) for j in [1,2]); spec=sum(zA(Al[0],U[k],be,V[k],nA) for k in [1,2])
        split=zs[1:m].abs().sum()+t*(orth.abs().sum()+spec.abs().sum())
        r=rhs.item(); val=(r-split.item())/r
        if val<worst[0]: worst=(val,c,zs[1:].abs().sum().item()/r)
    print('n=%d g=%g: worst split rel slack %.4f at a/g=%.2f (true LHS/RHS=%.4f)'%((n,g)+worst))
for n in [2,3,4]:
    run(n,1e-3)
