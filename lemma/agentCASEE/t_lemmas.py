# Numerical checks of the PROVED lemmas in PROOF.md
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from anchors import *
rng=np.random.default_rng(7)
def R(*s): return torch.tensor(rng.standard_normal(s)+1j*rng.standard_normal(s),dtype=CD)
# Lemma 2 (general-K Minkowski): sum_k sqrt(|a_k|^2 TrR_kk - <a_k|R_kk|a_k>) <= sqrt(|u0|^2 TrR - <u0|R|u0>)
worst=9
for tr in range(20000):
    K=int(rng.integers(1,5)); DA=int(rng.integers(1,5)); M=int(rng.integers(1,6))
    al=R(K,DA)*torch.tensor(rng.random((K,1))**3,dtype=CD); X=R(M,K,DA)
    if tr%3==0: X=X+ 3*al[None]  # near-degenerate
    u0=al.reshape(-1); Rm=sum(torch.outer(X[m].reshape(-1),X[m].reshape(-1).conj()) for m in range(M))
    lhs=sum(torch.sqrt(torch.clamp(nrm2(al[k])*torch.trace(Rm[k*DA:(k+1)*DA,k*DA:(k+1)*DA]).real-torch.vdot(al[k],Rm[k*DA:(k+1)*DA,k*DA:(k+1)*DA]@al[k]).real,min=0)) for k in range(K))
    rhs=torch.sqrt(torch.clamp(nrm2(u0)*torch.trace(Rm).real-torch.vdot(u0,Rm@u0).real,min=0))
    worst=min(worst,((rhs-lhs)/(rhs+1e-12)).item())
print('Lemma 2 (Minkowski, general K): min rel slack over 2e4 random = %.2e'%worst)
# Lemma 1 (sym/antisym form): z_{S'} = Ns+Na, z_{S'c} = 2t Na with Na = t^S' <u0v1|P_a^c L_S'|u1v0>
mx=0
for nA in [1,2]:
    DA=3**nA; n=nA+1
    for tr in range(4):
        u0,u1,v0,v1=[unit(R(3*DA)) for _ in range(4)]
        zs,_,_,_,_=ah_terms(u0,u1,v0,v1,n); m=2**nA
        # Na via antisym plane form: Na_S' = (1/2) sum_{j<k} <Phi_jk|t^S' L|Psi_jk>, Phi_jk=al_j v_k - al_k v_j, Psi_jk=u_j be_k - u_k be_j
        Al=peel(u0,nA);U=peel(u1,nA);Be=peel(v0,nA);V=peel(v1,nA)
        Na=0
        for j in range(3):
            for k in range(j+1,3):
                # <a(x)y - a'(x)y'| L |x(x)b - x'(x)b'> expanded into z^A terms: z(a,x,b,y)=t^S<a y|L|x b>
                Na=Na+0.5*(zA(Al[j],U[j],Be[k],V[k],nA)-zA(Al[j],U[k],Be[j],V[k],nA)-zA(Al[k],U[j],Be[k],V[j],nA)+zA(Al[k],U[k],Be[j],V[j],nA))
        mx=max(mx,(zs[m:]-2*t*Na).abs().max().item())
print('Lemma 1 (antisymmetric-plane form of c-sectors): max abs err %.1e'%mx)
# Lemma 3 (Schmidt-rank criterion): one-sided v0=|0>beta; rank of Phi_k = alpha_k (x) v_0 - alpha_0 (x) v_k for random v1
for name,(u0,v0) in {'product a(x)alpha':(torch.kron(unit(torch.tensor([0.6,0.8,0],dtype=CD)),unit(R(3))),torch.kron(ket([0],3),unit(R(3)))),
                     'orthogonal (alpha_0=0)':(torch.cat([torch.zeros(3,dtype=CD),R(6)]),torch.kron(ket([0],3),unit(R(3)))),
                     'case (E) phi+ vs |00>':get('phi_00',2)}.items():
    Al=peel(u0,1); ranks=[]
    for tr in range(5):
        V=peel(unit(R(9)),1)
        for k in [1,2]:
            Phi=(torch.outer(Al[k],V[0])-torch.outer(Al[0],V[k]))
            ranks.append(int((torch.linalg.svdvals(Phi)>1e-9).sum()))
    print('Lemma 3:',name,'max Schmidt rank of Phi_k over random v1:',max(ranks))
