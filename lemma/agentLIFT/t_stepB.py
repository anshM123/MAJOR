import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
rng=np.random.default_rng(5)
def rc(k): x=torch.tensor(rng.standard_normal(k)+1j*rng.standard_normal(k),dtype=CD); return x/torch.linalg.vector_norm(x)
for nA in [1,2]:
    n=nA+1; DA=3**nA; err=0; minI=9; minE=9; e0err=0
    for tr in range(100):
        al=rc(2*DA).reshape(2,DA); be=rc(DA)
        u0=torch.cat([al.reshape(-1),torch.zeros(DA,dtype=CD)]); v0=torch.cat([torch.zeros(2*DA,dtype=CD),be])
        u1=rc(3*DA); v1=rc(3*DA)
        zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
        U=u1.reshape(3,DA); V=v1.reshape(3,DA)
        zA=[sectors(Fvals(al[i],V[2],U[i],be,nA),nA) for i in range(2)]
        zsum=zA[0]+zA[1]
        L=zsum[1:].abs().sum()
        a=torch.vdot(u0,u1); b=torch.vdot(v1,v0)
        err=max(err,abs(zs.abs().sum()-((1+t)*L+t*abs(a*b))).item())
        eps0=sum(sectors(Fvals(al[i],be,al[i],be,nA),nA)[1:].sum().real for i in range(2))
        e0err=max(e0err,abs(e0-((1+t)*eps0+t)).item())
        eps1=sum(sectors(Fvals(U[i],V[2],U[i],V[2],nA),nA)[1:].sum().real for i in range(2))
        Del=torch.sqrt(torch.vdot(U[:2].reshape(-1),U[:2].reshape(-1)).real-abs(a)**2); Delp=torch.sqrt(torch.vdot(V[2],V[2]).real-abs(b)**2)
        minI=min(minI,(t*Del*Delp+torch.sqrt(eps0*eps1)-L).item())
    print('nA',nA,'max |LHS-(1+t)L-t|ab||',err,' max|e0-((1+t)eps0+t)|',e0err,' min LemmaI slack',minI)
