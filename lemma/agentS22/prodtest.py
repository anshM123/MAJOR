# max over unit product z of <z,P z>, P = projector onto a 2-plane (columns of orthonormal E). 1 iff plane contains a product vector.
import numpy as np
def prodmax(E, n, d, restarts=200, iters=300, rng=np.random.default_rng(0)):
    T = E.T.reshape((E.shape[1],)+(d,)*n)   # T[k, i1..in] = conj? we use <z,e_k> = sum conj(z) e_k
    best=0; bz=None
    for r in range(restarts):
        z=[rng.normal(size=d)+1j*rng.normal(size=d) for _ in range(n)]; z=[v/np.linalg.norm(v) for v in z]
        last=-1
        for it in range(iters):
            for i in range(n):
                # contract all sites except i with conj(z_j): get M[k, a] = <z_{-i}, e_k>(a)
                M=T
                for j in range(n-1,-1,-1):
                    if j==i: continue
                    M=np.tensordot(M, z[j].conj(), axes=([1+j],[0])) if False else M
                # simpler: build via einsum
                idx='abcdefghij'[:n]
                ops=[T]; sub='k'+idx
                terms=[]
                for j in range(n):
                    if j!=i: ops.append(z[j].conj()); terms.append(idx[j])
                M=np.einsum(sub+','+','.join(terms)+'->k'+idx[i], *ops)
                G=M.T@M.conj()   # <z,Pz> = z_i^dag (sum_k M_k M_k^dag) z_i
                w,V=np.linalg.eigh(M.T.conj().T@M.conj() if False else (M.conj().T@M).T)
                # value = sum_k |<z_i, M_k>|^2 = z_i^dag (sum_k M_k M_k^dag) z_i
                S=sum(np.outer(M[k],M[k].conj()) for k in range(M.shape[0]))
                w,V=np.linalg.eigh(S); z[i]=V[:,-1]; val=w[-1]
            if abs(val-last)<1e-14: break
            last=val
        if val>best: best=val; bz=[v.copy() for v in z]
    return best, bz
