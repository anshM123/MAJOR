import numpy as np
rng=np.random.default_rng(0)
Y=np.array([[0,-1j],[1j,0]]); YY=np.kron(Y,Y)
def wootters(r):
    R=r@YY@r.conj()@YY; ev=np.sqrt(np.abs(np.sort(np.linalg.eigvals(R).real)[::-1])); return max(0,ev[0]-ev[1]-ev[2]-ev[3])
def G4(r):
    T=r.reshape(2,2,2,2); rA=np.einsum('ajbj->ab',T); rL=np.einsum('jajb->ab',T)
    return 1-np.trace(rA@rA).real-np.trace(rL@rL).real+np.trace(r@r).real
worst=-9; worst2=-9
for k in range(20000):
    rank=rng.integers(1,5)
    X=rng.standard_normal((4,rank))+1j*rng.standard_normal((4,rank)); r=X@X.conj().T; r/=np.trace(r).real
    c=wootters(r); g=np.sqrt(max(G4(r),0)); worst=max(worst,c-g)
    # impose rho_L = I/2 by local filtering on L
    T=r.reshape(2,2,2,2); rL=np.einsum('jajb->ab',T); w,V=np.linalg.eigh(rL); M=V@np.diag(w**-0.5)@V.conj().T/np.sqrt(2)
    K=np.kron(np.eye(2),M); r2=K@r@K.conj().T; r2/=np.trace(r2).real
    worst2=max(worst2,wootters(r2)-np.sqrt(max(G4(r2),0)))
print('max C - sqrt(4G) general:',worst,' with rho_L=I/2:',worst2)
