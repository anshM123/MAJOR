# Corner family (n=2): best rank-2 product decomposition of the X-paired c-member, triangle step only.
# Phi_1 = alpha_1 (x) v_0 - alpha_0 (x) v_1 = sum_r a_r (x) y_r, (a_1,a_2)=(alpha_1,-alpha_0)G, (y_1,y_2)=(v_0,v_1)G^{-T}
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
n=2; nA=1
for g in [0.1,0.01]:
    s=np.sqrt(1-g*g); a=-2*g; b=np.sqrt(1-a*a)
    u0=g*kv([0,0])+s*kv([1,1]); v0=kv([0,0]); u1=u0.clone(); v1=a*kv([0,0])+b*kv([1,1])
    Al=peel(u0,nA); be=peel(v0,nA)[0]; U=peel(u1,nA); V=peel(v1,nA)
    rhs,zs=ah_rhs(u0,u1,v0,v1,n)
    Nabs=zs[1].abs()
    A0=torch.stack([Al[1],-Al[0]],1); Y0=torch.stack([V[0],V[1]],1)
    def f(x):
        G=torch.complex(x[:4],x[4:]).reshape(2,2)
        Ar=A0@G; Yr=Y0@torch.linalg.inv(G).T
        tot=sum(sabs(zA(Ar[:,r],U[1],be,Yr[:,r],nA)).sum() for r in range(2))
        return Nabs+t*tot
    rng=np.random.default_rng(0); best=9e9
    for st in range(30):
        val,x=minimize(f,rng.standard_normal(8),iters=300); best=min(best,val)
    print('g=%g: RHS=%.4e trueLHS=%.4e  best-decomposition triangle bound=%.4e  ratio=%.4f'%(g,rhs.item(),zs[1:].abs().sum().item(),best,best/rhs.item()))
