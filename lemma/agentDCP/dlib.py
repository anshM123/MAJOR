# DCP library (agentDCP). Sector tools + DCP 2x2 block.
import torch, itertools, numpy as np
from cplib import *
def site_apply(C,n,ops):
    """ops[i] in {'P','Q'}: P = trace direction Tr(c)I/3, Q = 1-P, applied at site i of operator C (3^n x 3^n)."""
    T=C.reshape((3,)*(2*n))
    I3=torch.eye(3,dtype=C.dtype)
    for i,o in enumerate(ops):
        tr=torch.diagonal(T,dim1=i,dim2=n+i).sum(-1)   # removes axes i,n+i
        # rebuild tr*I/3 at axes i,n+i
        shp=list(tr.shape)
        Pt=torch.einsum('...,ab->...ab',tr,I3)/3   # axes: others..., a, b
        # move a to position i, b to n+i
        Pt=torch.movedim(Pt,(-2,-1),(i,n+i))
        T = Pt if o=='P' else T-Pt
    return T.reshape(3**n,3**n)
def sectors(C,n):
    out={}
    for K in itertools.chain.from_iterable(itertools.combinations(range(n),r) for r in range(n+1)):
        out[K]=site_apply(C,n,['P' if i in K else 'Q' for i in range(n)])
    return out
def Qsec(X,n,Y=None):
    sx=sectors(X,n); sy=sx if Y is None else sectors(Y,n)
    return sum((1+(-2)**len(K))*torch.vdot(sx[K].reshape(-1),sy[K].reshape(-1)) for K in sx)
def svdframe(C,r=2):
    U,s,Vh=torch.linalg.svd(C); return U[:,:r],Vh[:r].conj().T,s[:r]
def dcp_block(x,y,n):
    G=Gfast(x,y,n,iso=False); idx=[0,3]; return G[idx][:,idx]
def dcp_stats(C,n):
    x,y,s=svdframe(C); M=dcp_block(x,y,n); e=torch.linalg.eigvalsh(M)
    S=(s**2).sum(); Ct=C.reshape((3,)*(2*n))
    sl=max(((ptrace(Ct,J,n).abs()**2).sum()/S).item() for r in range(2,n+1) for J in itertools.combinations(range(n),r)) if n>=2 else 0
    return dict(s=s.tolist(),ratio=(s[1]/s[0]).item(),slice=sl,M=M,eig=e.tolist(),detn=(torch.linalg.det(M).real/(torch.trace(M).real/2)**2).item())
