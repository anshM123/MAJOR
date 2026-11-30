import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentDDE')
import numpy as np, torch, math, itertools, symtb as S, ddelib as L
n=4; B,ann,al=S.build(n); D=len(B[n]); r=2
rng=np.random.default_rng(1)
U=rng.standard_normal((D,r))+1j*rng.standard_normal((D,r)); V=rng.standard_normal((D,r))+1j*rng.standard_normal((D,r))
t=S.tvec(torch.tensor(U),torch.tensor(V),n,ann,al); P=S.law(t,n).numpy()
# embed Dicke states into full space
def dicke(N):
    v=np.zeros(3**n,complex)
    for w in set(itertools.permutations([0]*N[0]+[1]*N[1]+[2]*N[2])):
        v[int(''.join(map(str,w)),3)]=1
    return v/np.linalg.norm(v)
E=np.array([dicke(N) for N in B[n]]).T
C=(E@U)@(E@V).conj().T
P2,_=L.click_law(C,n); print(np.round(P,8)); print(np.round(P2,8))
