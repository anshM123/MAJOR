# sector formula for one-sided entangled anchors: u0=sum_j |j>alpha_j, v0=|0>beta
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
rng=np.random.default_rng(3)
for nA in [1,2]:
    DA=3**nA; mx=0
    for tr in range(10):
        r=lambda k: torch.tensor(rng.standard_normal(k)+1j*rng.standard_normal(k),dtype=CD)
        A=r(3*DA).reshape(3,DA); be=r(DA); U=r(3*DA).reshape(3,DA); V=r(3*DA).reshape(3,DA)
        u0=A.reshape(-1); v0=torch.cat([be,torch.zeros(2*DA,dtype=CD)])
        zs,_,_,_,_=quantities(u0,U.reshape(-1),v0,V.reshape(-1),nA+1)
        # full sector vector ordering: subsets over (c, A...) with c first -> index = c*2^nA + S'
        zfull=torch.cat([torch.zeros(1,dtype=CD),zs])
        nonc=sum(zA(A[j],U[j],be,V[0],nA) for j in range(3))
        csec=t*(sum(zA(A[j],U[j],be,V[0],nA) for j in [1,2])-sum(zA(A[0],U[k],be,V[k],nA) for k in [1,2]))
        m=2**nA
        err=max((zfull[1:m]-nonc[1:]).abs().max().item(),(zfull[m:]-csec).abs().max().item())
        mx=max(mx,err)
    print('nA',nA,'max err',mx)
