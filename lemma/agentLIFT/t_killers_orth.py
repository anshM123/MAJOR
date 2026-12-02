# Evaluate (E*) and the orthogonal-lifting bound (T) on structured families. site c first; A = nA sites.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, itertools
from aht import *
nA=2; n=3; DA=9; D=27
def eA(a,b): return sectors(Fvals(a,b,a,b,nA),nA)[1:].sum().real
def nrm(v): return v/torch.linalg.vector_norm(v)
phi=nrm(ket([0,0])+ket([1,1])); psi=nrm(ket([0,1])+ket([1,0])); phim=nrm(ket([0,0])-ket([1,1])); psim=nrm(ket([0,1])-ket([1,0]))
g3=nrm(ket([0,0])+ket([1,1])+ket([2,2]))
k=2.0
def L(*parts):  # parts: list of (letter, vec) -> sum |letter> (x) vec
    out=torch.zeros(D,dtype=CD)
    for a,v in parts:
        e=torch.zeros(3,dtype=CD); e[a]=1; out=out+torch.kron(e,v)
    return out
fams={
 'bell_c': (L((0,phi),(2,psi)), L((2,phi),(0,psi))),
 'bell_c2': (L((0,phi),(1,psi),(2,phim)), L((2,psi),(1,phi),(0,psim))),
 'ghz_like': (nrm(ket([0,0,0])+ket([1,1,1])+ket([2,2,2])), nrm(ket([0,0,0])-ket([1,1,1]))),
 'block': (ket([0,0,0]), ket([2,1,1])),
 'block2': (nrm(ket([0,0,0])+ket([2,0,1])), nrm(ket([2,1,1])+ket([0,1,0]))),
 'Ck': (nrm(k*ket([0,0,0])-ket([1,1,0])), nrm(k*ket([1,0,0])-ket([0,0,2])-ket([2,1,1]))),
 'Ck_sw': (nrm(k*ket([2,0,0])-ket([1,1,0])), nrm(k*ket([0,0,0])-ket([2,0,2])-ket([1,1,1]))),
 'prodswap': (L((0,ket([0,0])),(2,ket([1,1]))), L((2,ket([0,0])),(0,ket([1,1])))),
 'tilted': (torch.kron(nrm(torch.tensor([1,0.3,0.4],dtype=CD)),phi), torch.kron(nrm(torch.tensor([0.2,0.1,1],dtype=CD)),psi)),
 'gsci': (nrm(sum(np.sign(np.linalg.det(np.eye(3)[list(p)]))*ket(list(p)) for p in itertools.permutations(range(3)))), g3.repeat(1) if False else nrm(ket([0,0,0])+ket([1,1,1])+ket([2,2,2]))),
}
def estar(u1,v1):
    zs,_,e1,_,_=quantities(u1,u1,v1,v1,n)
    U=u1.reshape(3,DA); V=v1.reshape(3,DA)
    eps1=eA(U[0],V[2])+eA(U[1],V[2])
    P=torch.sqrt(torch.vdot(U[0],U[0]).real+torch.vdot(U[1],U[1]).real)*torch.linalg.vector_norm(V[2])
    Q=torch.linalg.vector_norm(U[2])*torch.sqrt(torch.vdot(V[0],V[0]).real+torch.vdot(V[1],V[1]).real)
    return (e1-((1+t)*eps1+t*torch.clamp(P-Q,min=0)**2)).item()
rng=np.random.default_rng(0)
def rc(k): x=torch.tensor(rng.standard_normal(k)+1j*rng.standard_normal(k),dtype=CD); return x/torch.linalg.vector_norm(x)
for name,(u1,v1) in fams.items():
    # E* for all 6 relabelings of the c-letters (which letter plays '2')
    worst=9
    for perm in itertools.permutations(range(3)):
        P=torch.zeros(3,3,dtype=CD)
        for i,j in enumerate(perm): P[j,i]=1
        Pk=torch.kron(P,torch.eye(DA,dtype=CD))
        for (a,b) in [(u1,v1),(v1,u1)]:
            worst=min(worst,estar(Pk@a,Pk@b))
    # T bound with killer-ish anchors: u0 in span{0,1}(x)A, v0=|2>(x)beta, several choices
    tw=9
    for tr in range(20):
        al=rc(2*DA).reshape(2,DA) if tr%2 else torch.stack([phi,psi])/np.sqrt(2)
        u0=torch.cat([al.reshape(-1),torch.zeros(DA,dtype=CD)]); u0=u0/torch.linalg.vector_norm(u0)
        be=rc(DA) if tr%3 else phim
        v0=torch.cat([torch.zeros(2*DA,dtype=CD),be])
        for perm in itertools.permutations(range(3)):
            P=torch.zeros(3,3,dtype=CD)
            for i,j in enumerate(perm): P[j,i]=1
            Pk=torch.kron(P,torch.eye(DA,dtype=CD))
            a1,b1=Pk@u1,Pk@v1
            sl=ah_slack(u0,a1,v0,b1,n).item()
            tw=min(tw,sl)
    print('%-10s E* min slack %.4f   AH slack on orth-anchors %.4f'%(name,worst,tw))
