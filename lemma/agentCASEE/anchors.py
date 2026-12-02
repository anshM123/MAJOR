import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
def kv(word): return ket(list(word))
def nm(v): return v/torch.linalg.vector_norm(v)
def get(name, n):
    """case-(E) anchor pairs on n sites (site 0 = c)"""
    z=[0]*n
    if name=='phi_00':   # phi+ on sites 0,1 (x) |0..> vs |0..0>
        return nm(kv([0,0]+[0]*(n-2))+kv([1,1]+[0]*(n-2))), kv(z)
    if name=='phi_phi':
        p=nm(kv([0,0]+[0]*(n-2))+kv([1,1]+[0]*(n-2))); return p,p
    if name=='ghz_00':
        return nm(kv([0]*n)+kv([1]*n)), kv(z)
    if name=='ghz_ghzm':
        return nm(kv([0]*n)+kv([1]*n)), nm(kv([0]*n)-kv([1]*n))
    if name=='phi_psi':
        return nm(kv([0,0]+[0]*(n-2))+kv([1,1]+[0]*(n-2))), nm(kv([0,1]+[0]*(n-2))+kv([1,0]+[0]*(n-2)))
    if name=='tilt':     # u0 = cos|00>+sin|11>, v0=|0>(x)(|0>+|1>)/sqrt2
        return nm(np.cos(0.5)*kv([0,0]+[0]*(n-2))+np.sin(0.5)*kv([1,1]+[0]*(n-2))), nm(kv([0,0]+[0]*(n-2))+kv([0,1]+[0]*(n-2)))
    raise ValueError(name)
def mix(g, n, which='L+O', seed=0):
    """one-sided case-(E) anchors with ||alpha_0||=g (v0=|0>beta)."""
    nA=n-1; DA=3**nA; rr=np.random.default_rng(seed)
    if which=='L+O':
        al0=kv([0]*nA); om=kv([1]+[0]*(nA-1)); be=kv([0]*nA)
        u0=torch.cat([g*al0, np.sqrt(1-g*g)*om, torch.zeros(DA,dtype=CD)])
    else:  # random alpha_k, beta
        R=lambda: torch.tensor(rr.standard_normal(DA)+1j*rr.standard_normal(DA),dtype=CD)
        a0=unit(R()); W=torch.cat([R(),R()]); W=unit(W)
        u0=torch.cat([g*a0, np.sqrt(1-g*g)*W]); be=unit(R())
    v0=torch.cat([be,torch.zeros(2*DA,dtype=CD)])
    return u0,v0
