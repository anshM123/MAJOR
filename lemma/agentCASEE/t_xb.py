# XB candidate for X-paired bra Phi = a(x)y - a'(x)y' and product ket x(x)b:
# sum_{all S'} |<Phi| t^S' L_S' |x b>| <= ||x|| ||b|| ||Phi|| + sqrt(E_a E_y)/||Phi||,
# E_a = e(Tr_2 Phi Phi*, b b*), E_y = e(x x*, Tr_1 Phi Phi*)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); DA=3**nA
def parts(p):
    a,a2,y,y2,x,b=[cmat(p[2*DA*i:2*DA*(i+1)],(DA,)) for i in range(6)]
    z=zA(a,x,b,y,nA)-zA(a2,x,b,y2,nA)
    Phi=torch.kron(a,y)-torch.kron(a2,y2); P=Phi.reshape(DA,DA)
    nP=torch.linalg.vector_norm(Phi)
    # Tr_2 Phi Phi* = P P^*, Tr_1 = P^T conj(P)
    R=P@P.conj().T; S=(P.T@P.conj())
    # energies via eigen-decomp of R,S
    def ep(Rm,Sm):
        w1,V1=torch.linalg.eigh(Rm); w2,V2=torch.linalg.eigh(Sm)
        return sum(w1[i].clamp(min=0)*w2[j].clamp(min=0)*eA(V1[:,i],V2[:,j],nA) for i in range(DA) for j in range(DA))
    Ea=ep(R,torch.outer(b,b.conj())); Ey=ep(torch.outer(x,x.conj()),S)
    rhs=torch.linalg.vector_norm(x)*torch.linalg.vector_norm(b)*nP+torch.sqrt(Ea*Ey+1e-30)/nP
    return sabs(z).sum(),rhs
def f(p):
    l,r=parts(p); return (r-l)/r
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(12*DA),iters=300); best=min(best,val)
print('XB nA',nA,'min rel %.3e'%best)
