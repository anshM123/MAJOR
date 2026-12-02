# AAMAH (matrix anchor with inert ancillas, u-side K=3, v-side L=2), family M: adversarial check
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); DA=3**nA; K=3; L=2; M=2
sz=[K*DA,L*DA,M*K*DA,M*L*DA]
def unpack(x):
    out=[];o=0
    for s in sz: out.append(torch.complex(x[o:o+s],x[o+s:o+2*s])); o+=2*s
    U0=out[0].reshape(K,DA); V0=out[1].reshape(L,DA); X=out[2].reshape(M,K,DA); Y=out[3].reshape(M,L,DA)
    return U0/torch.linalg.norm(U0),V0/torch.linalg.norm(V0),X,Y
def f(x):
    U0,V0,X,Y=unpack(x)
    lhs=sum(sabs(zin(U0,X[m],V0,Y[m],nA)[1:]).sum() for m in range(M))
    a=sum(wed2(U0.reshape(-1),X[m].reshape(-1)) for m in range(M)); b=sum(wed2(V0.reshape(-1),Y[m].reshape(-1)) for m in range(M))
    e0=ein(U0,V0,nA); e1=sum(ein(X[m],Y[mm],nA) for m in range(M) for mm in range(M))
    rhs=t*torch.sqrt(a*b+1e-30)+torch.sqrt(e0*e1+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(2*sum(sz)),iters=400); best=min(best,val)
print('AAMAH nA',nA,'min rel slack %.3e'%best)
