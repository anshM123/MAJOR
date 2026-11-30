# CP library. G_{(kl),(k'l')} = <b_{kl'}, b_{k'l}> + delta, b_{kl} = eps^{(x)n}(x_k (x) y_l), x,y orthonormal.
import torch, itertools, numpy as np
torch.set_default_dtype(torch.float64)
CD=torch.complex128
eps=torch.zeros(3,3,3,dtype=CD)
for (a,i,j),s in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((1,0,2),-1),((2,1,0),-1)]: eps[a,i,j]=s
def Kten(X,Y,n):
    r1,r2=X.shape[1],Y.shape[1]
    T=torch.einsum('ak,bl->abkl',X,Y).reshape((3,)*(2*n)+(r1,r2))
    for s in range(n):
        m=n-s
        T=torch.tensordot(eps.to(T.dtype),T,dims=([1,2],[s,s+m]))
        T=torch.movedim(T,0,s)
    return T.reshape(3**n,r1,r2)
def orth(X):
    Q,R=torch.linalg.qr(X); return Q
def Gfast(X,Y,n,iso=True):
    if iso: X=orth(X); Y=orth(Y)
    K=Kten(X,Y,n)  # a,k,l
    # G[k,l,k',l'] = sum_a conj K[a,k,l'] K[a,k',l]
    G=torch.einsum('akm,bjl->kljm',K.conj(),K) if False else torch.einsum('akq,ajl->klj q'.replace(' ',''),K.conj(),K)
    G=G.reshape(4,4)+torch.eye(4,dtype=CD)
    return G
def ptrace(T,J,n):
    cur=list(range(n))
    for s in sorted(J,reverse=True):
        m=len(cur); p=cur.index(s); T=torch.diagonal(T,dim1=p,dim2=m+p).sum(-1); cur.pop(p)
    return T
def Dfun(C,n):
    Ct=C.reshape((3,)*(2*n)); tot=0
    for r in range(n+1):
        for J in itertools.combinations(range(n),r):
            tot=tot+(-1)**r*(ptrace(Ct,J,n).abs()**2).sum()
    return tot
def marg(T,keep,n):
    letters='abcdefghijklmnop'
    a=letters[:n]+'z'
    b=''.join(letters[i] if i not in keep else letters[i].upper() for i in range(n))+'Z'
    out=''.join(letters[i] for i in keep)+'z'+''.join(letters[i].upper() for i in keep)+'Z'
    R=torch.einsum(a+','+b+'->'+out,T,T.conj()); m=int(round(R.numel()**.5)); return R.reshape(m,m)
def fK(X,Y,n,K):
    # ||Tr_K C||^2 with C = X Y^dag  (K = traced set) = Tr rho^X_{K^c E} rho^Y_{K^c E}?  use: ||Tr_K C||^2 = Tr(A B^T) with marginals on K
    TX=X.reshape((3,)*n+(X.shape[-1],)); TY=Y.reshape((3,)*n+(Y.shape[-1],))
    A=marg(TX,K,n); B=marg(TY,K,n); return torch.real(torch.sum(A*B.T))
def S2(X,Y,n):
    return sum(fK(X,Y,n,J) for J in itertools.combinations(range(n),2))
def S1(X,Y,n):
    return sum(fK(X,Y,n,(i,)) for i in range(n))
def S0(X,Y,n):
    return fK(X,Y,n,())
def Xi(x,y,n):
    K=Kten(x,y,n).reshape(3**n,4)  # columns b_{kl}
    return K.conj().T@K
