# explicit refutation of the orth/spec split of the c-sector (one-sided case (E), n=2):
# u0 = g|00>+s|11>, v0=|00>, u1=u0, v1 = a|00>+b|11> (a real, b=sqrt(1-a^2)).
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
n=2; nA=1
def split_and_rhs(g,a):
    s=np.sqrt(1-g*g); u0=g*kv([0,0])+s*kv([1,1]); v0=kv([0,0]); u1=u0.clone(); v1=a*kv([0,0])+np.sqrt(1-a*a)*kv([1,1])
    Al=peel(u0,nA); be=peel(v0,nA)[0]; U=peel(u1,nA); V=peel(v1,nA)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    orth=sum(zA(Al[j],U[j],be,V[0],nA) for j in [1,2]); spec=sum(zA(Al[0],U[k],be,V[k],nA) for k in [1,2])
    split=zs[1].abs()+t*(orth.abs().sum()+spec.abs().sum())
    true=zs[1:].abs().sum()
    return split.item(),true.item(),rhs.item()
for g in [0.3,0.1,0.01,0.001]:
    worst=(9,None)
    for a in np.linspace(-0.999,0.999,4001):
        sp,tr,r=split_and_rhs(g,a)
        if r>0 and (r-sp)/r<worst[0]: worst=((r-sp)/r,a,sp,tr,r)
    print('g=%g worst rel slack of split %.4f at a=%.4f  split=%.4e trueLHS=%.4e RHS=%.4e'%((g,)+worst))
