# (FF): family full P1x at (2,3): ||Z_A||_1 + 1/4 sum_{j} N(sigma_{beta_j}) <= DA_U DA_V + sqrt(E0E1), standard B-plane basis on both sides
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d"); from lib import *
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); mode=sys.argv[4]
N=nuc if mode=='1' else fro
def f(x):
    c=lambda o: torch.complex(x[o:o+6],x[o+6:o+12]).reshape(2,3)
    U0=c(0); V0=c(12); Us=[c(24+12*k) for k in range(K)]; Vs=[c(24+12*K+12*k) for k in range(K)]
    Z,DU,DV,E0,E1=fam23(U0,V0,Us,Vs)
    lhs=nuc(Z)+sum(N(sig(U0,V0,Us,Vs,PL[j],PL[j])) for j in range(3))/4
    rhs=torch.sqrt(DU*DV+1e-30)+torch.sqrt(E0*E1+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(24+24*K),iters=600); best=min(best,v)
    print(s,'%.3e'%v,flush=True)
print('FF mode',mode,'K',K,'min rel slack %.3e'%best,flush=True)
