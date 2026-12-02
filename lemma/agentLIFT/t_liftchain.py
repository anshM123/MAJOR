# Verify generalized spectator lifting chain on random configs: A = first m sites, B = last n-m sites, w=|0..0> on B
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, itertools
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); m=int(sys.argv[2]); trials=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
DA=3**m; DB=3**(n-m); D=3**n
def rc(k): x=torch.tensor(rng.standard_normal(k)+1j*rng.standard_normal(k),dtype=CD); return x/torch.linalg.vector_norm(x)
words=list(itertools.product(range(3),repeat=n-m))
exc=[tuple(int(c!=0) for c in x) for x in words]
worst={'pattern':0,'D':9,'E':9,'final':9,'AMAHslack':9}
for tr in range(trials):
    u0p,v0p=rc(DA),rc(DA)
    # bias u1,v1 toward structured: mix of random and near-anchor
    u1,v1=rc(D),rc(D)
    if tr%3==1: u1=u1*0.3+torch.kron(u0p,ket([0]*(n-m)))*0.7*torch.exp(1j*torch.tensor(rng.uniform(0,6))); u1=u1/torch.linalg.vector_norm(u1)
    if tr%3==2: v1=v1*0.3+torch.kron(rc(DA),ket([1]*(n-m))); v1=v1/torch.linalg.vector_norm(v1)
    w=ket([0]*(n-m)); u0=torch.kron(u0p,w); v0=torch.kron(v0p,w)
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    Ks=setup(n)[0][1:]
    U1=u1.reshape(DA,DB); V1=v1.reshape(DA,DB)
    # pattern formula check
    zA={}
    for xi,x in enumerate(words):
        zA[xi]=sectors(Fvals(u0p,V1[:,xi],U1[:,xi],v0p,m),m)  # includes empty sector index 0
        zA[xi][0]=torch.vdot(u0p,U1[:,xi])*torch.vdot(V1[:,xi],v0p)
    KA=setup(m)[0]
    err=0
    for si,S in enumerate(Ks):
        SA=S[:m]; T=S[m:]; ia=KA.index(SA)
        pred=(-t)**sum(T)*sum(zA[xi][ia] for xi,x in enumerate(words) if exc[xi]==T)
        err=max(err,abs(pred-zs[si]).item())
    worst['pattern']=max(worst['pattern'],err)
    # scaled family for AMAH
    om=[t**sum(exc[xi]) for xi in range(len(words))]
    Lnon=sum(om[xi]*zA[xi][1:].abs().sum() for xi in range(len(words)))
    L0=sum(om[xi]*zA[xi][0].abs() for xi in range(1,len(words)))
    DUt=sum(om[xi]*(torch.vdot(U1[:,xi],U1[:,xi]).real-torch.vdot(u0p,U1[:,xi]).abs()**2) for xi in range(len(words)))
    DVt=sum(om[xi]*(torch.vdot(V1[:,xi],V1[:,xi]).real-torch.vdot(v0p,V1[:,xi]).abs()**2) for xi in range(len(words)))
    Et=sum(np.sqrt(om[xi]*om[yi])*sectors(Fvals(U1[:,xi],V1[:,yi],U1[:,xi],V1[:,yi],m),m)[1:].sum().real for xi in range(len(words)) for yi in range(len(words)))
    amah_rhs=t*torch.sqrt(DUt*DVt)+torch.sqrt(e0*Et)
    worst['AMAHslack']=min(worst['AMAHslack'],(amah_rhs-Lnon).item())
    # D step: t sqrt(DUt DVt) + L0 <= t DU DV  (using t^|x|<=t)
    worst['D']=min(worst['D'],(t*torch.sqrt(DU2*DV2)-t*torch.sqrt(DUt*DVt)-L0).item())
    worst['E']=min(worst['E'],(e1-Et).item())
    worst['final']=min(worst['final'],(t*torch.sqrt(DU2*DV2)+torch.sqrt(e0*e1)-zs.abs().sum()).item())
print('n',n,'m',m,worst)
