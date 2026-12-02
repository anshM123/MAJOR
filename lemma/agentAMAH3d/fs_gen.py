# (FS) at (2,dB) for general dB: ||Z_A||_1 + 1/4||Mhat||_1 <= DA_U DA_V + sqrt(E0E1), Mhat over all coordinate B-planes
import sys, itertools; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d"); from lib import *
dB=int(sys.argv[1]); K=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
PLg=list(itertools.combinations(range(dB),2))
def Mhat(U0,V0,Us,Vs):
    return torch.stack([torch.stack([dd(Sm(U0,U,list(p)),Sm(V0,V,list(q))) for V in Vs for q in PLg]) for U in Us for p in PLg])
n=2*dB
def f(x):
    c=lambda o: torch.complex(x[o:o+n],x[o+n:o+2*n]).reshape(2,dB)
    U0=c(0); V0=c(2*n); Us=[c(4*n+2*n*k) for k in range(K)]; Vs=[c(4*n+2*n*K+2*n*k) for k in range(K)]
    Z,DU,DV,E0,E1=fam23(U0,V0,Us,Vs)
    lhs=nuc(Z)+0.25*torch.linalg.svdvals(Mhat(U0,V0,Us,Vs)).sum()
    rhs=torch.sqrt(DU*DV+1e-30)+torch.sqrt(E0*E1+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(4*n+4*n*K),iters=600); best=min(best,v)
print('FS (2,%d) K %d min rel slack %.3e'%(dB,K,best),flush=True)
