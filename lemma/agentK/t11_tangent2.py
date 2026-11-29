"""Second-order form at the zero pair (a, i a), Q^+(a) = 0:
L2(al,be) = q(a^(be - i al)) + g [ q(S1) + 4 Im(al^T Z conj(be)) ],  S1 = Im(a be^+ - be a^+) - Re(al a^+ + a al^+),
Z = B^{(x)n} S0, S0 = -2 Re(a a^+).   g*(a) = 1/ max(-D/N)."""
import numpy as np, klib, sys
def forms(dims, a):
    m=len(a)
    S0=-2*np.real(np.outer(a,a.conj())); Z=klib.Bmix(S0,dims)
    basis=[]  # real basis of (al,be) in C^m x C^m
    for which in (0,1):
        for k in range(m):
            for ph in (1,1j):
                al=np.zeros(m,complex); be=np.zeros(m,complex)
                (al if which==0 else be)[k]=ph; basis.append((al,be))
    Nops=[]; Sops=[]
    for al,be in basis:
        c=be-1j*al; Nops.append(np.outer(a,c)-np.outer(c,a))
        Sops.append(np.imag(np.outer(a,be.conj())-np.outer(be,a.conj()))-np.real(np.outer(al,a.conj())+np.outer(a,al.conj())))
    def gramq(ops):
        F=np.array([o.ravel() for o in ops]); BF=np.array([klib.Bmix(o,dims).ravel() for o in ops])
        G=np.real(F.conj()@BF.T); return (G+G.T)/2
    NN=gramq(Nops); SS=gramq(Sops)
    # cross term 4 Im(al^T Z conj(be)) as symmetric matrix
    Al=np.array([b[0] for b in basis]); Be=np.array([b[1] for b in basis])
    C=4*np.imag(Al@Z@Be.conj().T); C=(C+C.T)/2
    # first-order term q(S0,S1)
    first=np.array([np.sum(Z*o) for o in Sops])
    return NN, SS+C, first
def gstar(NN,DD):
    ev,U=np.linalg.eigh(NN); keep=ev>1e-9*ev.max()
    Uk=U[:,~keep]; Ur=U[:,keep]
    kerD=np.linalg.eigvalsh(-Uk.T@DD@Uk).max() if Uk.shape[1] else 0
    W=Ur@np.diag(ev[keep]**-0.5); M=W.T@(-DD)@W; mu,V=np.linalg.eigh((M+M.T)/2)
    # Schur-complement-style: if ker part negative definite, handle cross terms by bisection on g
    return mu.max(), kerD, np.linalg.norm(Uk.T@DD@Ur)
def gstar_bisect(NN,DD,lo=0.5,hi=10):
    for it in range(60):
        mid=(lo+hi)/2
        if np.linalg.eigvalsh(NN+mid*DD).min() < -1e-11*np.abs(NN).max(): hi=mid
        else: lo=mid
    return lo,hi
if __name__=='__main__':
    v=np.array([1,1j,0])/np.sqrt(2)
    for n in range(int(sys.argv[2]) if len(sys.argv)>2 else 2,int(sys.argv[1])+1):
        k=n-1; ghz=np.zeros(2**k); ghz[0]=ghz[-1]=1/np.sqrt(2)
        a=np.kron(v,ghz); dims=[3]+[2]*k
        NN,DD,first=forms(dims,a)
        lo,hi=gstar_bisect(NN,DD)
        pred=2+2/(2**(n-2)-(n%2))
        print(n,'first-order max',np.abs(first).max(),' g* in',lo,hi,' pred',pred, flush=True)
