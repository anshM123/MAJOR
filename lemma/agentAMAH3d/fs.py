# (FS): ||Z_A||_1 + 1/4 ||Mhat||_1 <= DA_U DA_V + sqrt(E0E1),  Mhat[(k,j),(l,j')] = <S_j(u0,u^k), S_j'(v0,v^l)>_det  (3K x 3K)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d"); from lib import *
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); c4=float(sys.argv[4]) if len(sys.argv)>4 else 0.25
def Mhat(U0,V0,Us,Vs):
    rows=[]
    for U in Us:
        for j in range(3):
            rows.append(torch.stack([dd(Sm(U0,U,PL[j]),Sm(V0,V,PL[jj])) for V in Vs for jj in range(3)]))
    return torch.stack(rows)
def f(x):
    c=lambda o: torch.complex(x[o:o+6],x[o+6:o+12]).reshape(2,3)
    U0=c(0); V0=c(12); Us=[c(24+12*k) for k in range(K)]; Vs=[c(24+12*K+12*k) for k in range(K)]
    Z,DU,DV,E0,E1=fam23(U0,V0,Us,Vs)
    lhs=nuc(Z)+c4*nuc(Mhat(U0,V0,Us,Vs))
    rhs=torch.sqrt(DU*DV+1e-30)+torch.sqrt(E0*E1+1e-30)
    return (rhs-lhs)/rhs
if __name__=='__main__':
    best=9
    for s in range(starts):
        v,x=minimize(f,rng.standard_normal(24+24*K),iters=600); best=min(best,v)
        print(s,'%.3e'%v,flush=True)
    print('FS K',K,'c',c4,'min rel slack %.3e'%best,flush=True)
