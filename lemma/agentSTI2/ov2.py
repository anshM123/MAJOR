"""Fast n=2 overlap with the equality set by full alternation over (a, P, theta)."""
import numpy as np

_THG=np.linspace(0,2*np.pi,25)[:-1]
def _grid_th(X):
    E=np.exp(1j*_THG)[None,:,None,None]; Xb=X[:,None]
    H=(E*Xb+np.conj(E)*np.conj(np.swapaxes(Xb,-1,-2)))/2
    w=np.linalg.eigvalsh(H); return _THG[np.argmax(w[...,1]+w[...,2],1)]

def _alt(Tm, a, th, iters):
    """Tm (3,3,3,3) P-site first: Tm[p,s,q,t]. a (M,3), th (M,). Maximise Re e^{ith} Tr(P X_a)."""
    for it in range(iters):
        X=np.einsum('ms,psqt,mt->mpq',a.conj(),Tm,a)
        if it%10==0: th=_grid_th(X)
        e=np.exp(1j*th)[:,None,None]
        H=(e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2
        w,V=np.linalg.eigh(H); P=np.einsum('mpk,mqk->mpq',V[:,:,1:],V[:,:,1:].conj())
        th=-np.angle(np.einsum('mqp,mpq->m',P,X))
        M=np.einsum('mqp,psqt->mst',P,Tm)
        e=np.exp(1j*th)[:,None,None]
        H=(e*M+np.conj(e)*np.conj(np.swapaxes(M,-1,-2)))/2
        w,U=np.linalg.eigh(H); a=U[:,:,-1]
    X=np.einsum('ms,psqt,mt->mpq',a.conj(),Tm,a)
    e=np.exp(1j*th)[:,None,None]
    H=(e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2
    w,V=np.linalg.eigh(H); P=np.einsum('mpk,mqk->mpq',V[:,:,1:],V[:,:,1:].conj())
    z=np.einsum('mqp,mpq->m',P,X)
    return abs(z), a, -np.angle(z), P

def overlap(C, starts=8, iters=30, rng=None, warm=None):
    """C 9x9. returns (ov, F, warm) with ov = sup |<E,C>|^2/|C|^2 (feasible lower bound), F = P(x)aa^dag (9x9) maximiser."""
    if rng is None: rng=np.random.default_rng(1)
    N=np.vdot(C,C).real; T=C.reshape(3,3,3,3); best=(-1,None,None)
    for site in (0,1):
        Tm = T if site==0 else T.transpose(1,0,3,2)
        A=list(np.eye(3,dtype=complex))
        for _ in range(starts):
            v=rng.standard_normal(3)+1j*rng.standard_normal(3); A.append(v/np.linalg.norm(v))
        if warm is not None: A.append(warm[site])
        a=np.array(A); th=np.zeros(len(A))
        z,a,th,P=_alt(Tm,a,th,iters)
        # re-run from each with several initial theta to avoid phase traps
        k=int(np.argmax(z)); v=z[k]**2/2/N
        if v>best[0]:
            aa=np.outer(a[k],a[k].conj()); F=np.kron(P[k],aa) if site==0 else np.kron(aa,P[k])
            best=(v,F,site)
        if site==0: a0=a[k]
        else: a1=a[k]
    return best[0], best[1], (a0,a1)

def overlap_batch(Cs, starts=8, iters=40, rng=None):
    """Cs (K,9,9). returns ov (K,)"""
    if rng is None: rng=np.random.default_rng(2)
    K=Cs.shape[0]; N=np.einsum('kij,kij->k',Cs.conj(),Cs).real; best=np.zeros(K)
    for site in (0,1):
        T=Cs.reshape(K,3,3,3,3)
        if site==1: T=T.transpose(0,2,1,4,3)
        A=[np.tile(e,(K,1)) for e in np.eye(3,dtype=complex)]
        for _ in range(starts):
            v=rng.standard_normal((K,3))+1j*rng.standard_normal((K,3)); A.append(v/np.linalg.norm(v,axis=1,keepdims=True))
        m=len(A); a=np.stack(A,1).reshape(K*m,3)
        Tm=np.repeat(T[:,None],m,1).reshape(K*m,3,3,3,3)
        th=np.zeros(K*m)
        for it in range(iters):
            X=np.einsum('ms,mpsqt,mt->mpq',a.conj(),Tm,a)
            if it%10==0: th=_grid_th(X)
            e=np.exp(1j*th)[:,None,None]
            H=(e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2
            w,V=np.linalg.eigh(H); P=np.einsum('mpk,mqk->mpq',V[:,:,1:],V[:,:,1:].conj())
            th=-np.angle(np.einsum('mqp,mpq->m',P,X))
            M=np.einsum('mqp,mpsqt->mst',P,Tm)
            e=np.exp(1j*th)[:,None,None]
            H=(e*M+np.conj(e)*np.conj(np.swapaxes(M,-1,-2)))/2
            w,U=np.linalg.eigh(H); a=U[:,:,-1]
        X=np.einsum('ms,mpsqt,mt->mpq',a.conj(),Tm,a)
        e=np.exp(1j*th)[:,None,None]
        H=(e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2
        w=np.linalg.eigvalsh(H); z=w[:,1]+w[:,2]
        best=np.maximum(best,(z.reshape(K,m).max(1))**2/2/N)
    return best
