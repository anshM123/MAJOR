# normal form for (2,3) family P1x data and check against original definitions
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d"); from lib import *
import numpy as np
e=np.array([[0.,1.],[-1.,0.]])
def adj(M): return np.array([[M[1,1],-M[0,1]],[-M[1,0],M[0,0]]])
def tl(M): return M-np.trace(M)/2*np.eye(2)
def detp(S,T): return np.trace(S)*np.trace(T)-np.trace(S@T)
def sym_(M): return (M+M.T)/2
def orig(U0,V0,Us,Vs):
    t=lambda a: torch.tensor(a,dtype=CD)
    Z,DU,DV,E0,E1=fam23(t(U0),t(V0),[t(u) for u in Us],[t(v) for v in Vs])
    M=np.array([[dd(Sm(t(U0),t(U),PL[j]),Sm(t(V0),t(V),PL[jj])).item() for V in Vs for jj in range(3)] for U in Us for j in range(3)])
    return Z.numpy(),DU.item(),DV.item(),E0.item(),E1.item(),M
def from_nf(lam,Xs,xs,Ys,ys):
    L=np.diag([lam,1/lam]).astype(complex)
    U0=np.hstack([np.eye(2),np.zeros((2,1))]); V0=np.hstack([L,np.zeros((2,1))])
    Us=[np.hstack([adj(X),(e@x)[:,None]]) for X,x in zip(Xs,xs)]
    Vs=[np.hstack([L@Y,(L@y)[:,None]]) for Y,y in zip(Ys,ys)]
    return U0,V0,Us,Vs
def nf_quant(lam,Xs,xs,Ys,ys):
    L=np.diag([lam,1/lam]).astype(complex)
    Z=np.array([[np.trace(X@L@Y.conj().T@L) for Y in Ys] for X in Xs])
    Xh=[np.vstack([X,x[None,:]]) for X,x in zip(Xs,xs)]; Yh=[np.hstack([Y,y[:,None]]) for Y,y in zip(Ys,ys)]
    E1=sum(np.linalg.norm(A@L@B)**2 for A in Xh for B in Yh); E0=np.trace(L@L).real
    DU=sum(np.linalg.norm(tl(X))**2+0.5*np.linalg.norm(x)**2 for X,x in zip(Xs,xs))
    DV=sum(np.linalg.norm(tl(Y))**2+0.5*np.linalg.norm(y)**2 for Y,y in zip(Ys,ys))
    E2=np.eye(2)
    def Su(X,x,b): return -2*tl(X)@e if b==2 else 2*e@sym_(np.outer(E2[b],x))@e.T
    def Sv(Y,y,b): return 2*L@tl(Y)@e@L if b==2 else 2*L@sym_(e@np.outer(E2[b],y))@L
    M=np.array([[detp(Su(X,x,b),Sv(Y,y,bb)) for Y,y in zip(Ys,ys) for bb in range(3)] for X,x in zip(Xs,xs) for b in range(3)])
    return Z,DU,DV,E0,E1,M
if __name__=='__main__':
    rng=np.random.default_rng(0)
    c=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
    for K in [1,2,3]:
        lam=0.3+rng.random()*2
        Xs=[c(2,2) for _ in range(K)]; xs=[c(2) for _ in range(K)]; Ys=[c(2,2) for _ in range(K)]; ys=[c(2) for _ in range(K)]
        a=orig(*from_nf(lam,Xs,xs,Ys,ys)); b=nf_quant(lam,Xs,xs,Ys,ys)
        print(K,[np.abs(np.asarray(p)-np.asarray(q)).max() for p,q in zip(a[:5],b[:5])], 'M sv', np.linalg.svd(a[5],compute_uv=False).round(6), np.linalg.svd(b[5],compute_uv=False).round(6))
