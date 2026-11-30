# DCP library (agentDCP). Sector tools + DCP 2x2 block.
import torch, itertools, numpy as np
from cplib import *
torch.set_num_threads(1)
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
def sector_coords_high(C,n):
    """independent complex coordinates of all sector components C_K, |K|>=2 (vanish iff C on slice)."""
    Ct=C.reshape((3,)*(2*n)); out=[]
    mask1=torch.ones(3,3,dtype=torch.bool); mask1[2,2]=False
    for r in range(2,n+1):
        for K in itertools.combinations(range(n),r):
            T=ptrace(Ct,K,n); m=n-r
            if m==0: out.append(T.reshape(1)); continue
            for i in range(m):
                tr=torch.diagonal(T,dim1=i,dim2=m+i).sum(-1)
                Pt=torch.movedim(torch.einsum('...,ab->...ab',tr,torch.eye(3,dtype=T.dtype))/3,(-2,-1),(i,m+i))
                T=T-Pt
            # permute to (a1,b1,a2,b2,...) and mask
            perm=[k for i in range(m) for k in (i,m+i)]
            T=T.permute(perm).reshape((9,)*m)
            mk=mask1.reshape(9)
            for i in range(m): T=T.index_select(i,mk.nonzero().squeeze(1))
            out.append(T.reshape(-1))
    return torch.cat(out)
def sector_data(C,n):
    """h_k(D1), g_k(D2), m1 = <P1 D1,P1 D2>, H1 = sum_{k>=2}(1-(-2)^k)h_k, MA = Gram of 2||Z||^2-3||P1 Z||^2 on span{D1,D2}."""
    x,y,s=svdframe(C); rho=(s[1]/s[0]).item()
    D1=torch.outer(x[:,0],y[:,0].conj()); D2=torch.outer(x[:,1],y[:,1].conj())
    S1s=sectors(D1,n); S2s=sectors(D2,n)
    h=[0.]*(n+1); g=[0.]*(n+1); m=[0j]*(n+1)
    for K in S1s:
        k=len(K); h[k]+=(S1s[K].abs()**2).sum().item(); g[k]+=(S2s[K].abs()**2).sum().item(); m[k]+=complex(torch.vdot(S1s[K].reshape(-1),S2s[K].reshape(-1)))
    H1=sum((1-(-2)**k)*h[k] for k in range(2,n+1)); H2=sum((1-(-2)**k)*g[k] for k in range(2,n+1))
    MA=np.array([[2-3*h[1],-3*m[1]],[-3*np.conj(m[1]),2-3*g[1]]])
    P1g=np.array([[h[1],m[1]],[np.conj(m[1]),g[1]]])
    return dict(rho=rho,h=h,g=g,m=m,H1=H1,H2=H2,MA=MA,eigMA=np.linalg.eigvalsh(MA),FO1=np.linalg.eigvalsh(P1g)[-1])
from math import comb
def sector_weights(X,Y,n):
    """w_k = sum_{|K|=k} ||(XY^dag)_K||^2, differentiable, via all partial-trace norms."""
    T=[sum(fK(X,Y,n,J) for J in itertools.combinations(range(n),j)) for j in range(n+1)]
    return [sum((-1)**(k-j)*comb(k,j)*T[k]/3**k for k in range(j,n+1)) for j in range(n+1)]
def pencil_data(x,y,n):
    """differentiable: h (sector weights of D1), g (of D2), m1 = <P1D1,P1D2>, H1."""
    h=sector_weights(x[:,:1],y[:,:1],n); g=sector_weights(x[:,1:],y[:,1:],n)
    Xp=torch.cat([x[:,:1],x[:,1:]],1)
    wp=sector_weights(x,y,n)[1]                       # ||P1(D1+D2)||^2
    wm=sector_weights(x*torch.tensor([1,-1],dtype=CD),y,n)[1]
    wi=sector_weights(x*torch.tensor([1,1j],dtype=CD),y,n)[1]   # D1 + i D2
    wmi=sector_weights(x*torch.tensor([1,-1j],dtype=CD),y,n)[1]
    m1=((wp-wm)+1j*(wmi-wi))/4   # <P1D1,P1D2> with <A,B>=Tr A^dag B ... sign conv checked numerically
    H1=sum((1-(-2)**k)*h[k] for k in range(2,n+1))
    return h,g,m1,H1
