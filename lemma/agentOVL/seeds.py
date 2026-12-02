import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
def pack(al,be,u1,v1):
    f=lambda v: torch.cat([v.real,v.imag])
    return torch.cat([f(al),f(be),f(u1),f(v1)]).detach()
def kv(word,d=3):
    v=torch.zeros(d**len(word),dtype=CD); i=0
    for w in word: i=i*d+w
    v[i]=1; return v
def o3(g):
    # O3 adapted: c=site0, alpha=|11>, beta=|00>, u1=(|000>+|111>)/sqrt2, v1=(|011>+|100>)/sqrt2  (nA=2)
    al=kv([1,1]); be=kv([0,0])
    u1=(kv([0,0,0])+kv([1,1,1]))/np.sqrt(2); v1=(kv([0,1,1])+kv([1,0,0]))/np.sqrt(2)
    return pack(al,be,u1,v1)
def embed1(x1,g):
    al,be,u0,v0,u1,v1=build(x1,g,1,None)
    e=torch.tensor([1,0,0],dtype=CD); E=lambda v: torch.kron(v,e)
    U=u1.reshape(3,3); V=v1.reshape(3,3)
    return pack(E(al),E(be),torch.cat([E(U[k]) for k in range(3)]),torch.cat([E(V[k]) for k in range(3)]))
def seedlist(g,K,rng,nA=2,noise=0.05):
    out=[]
    base=[o3(g)]
    try: base.append(embed1(torch.load('/home/user/MAJOR/lemma/agentOVL/cfg_amahF_fail_g0.90.pt'),g))
    except Exception: pass
    for k in range(K):
        b=base[k%len(base)]
        out.append(b+noise*(k//len(base))*torch.tensor(rng.standard_normal(b.shape[0])))
    return out
