# Independent check of an adapted-compression violation: explicit kron projectors, slow q (sum over J).
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
f=sys.argv[1]; k=int(sys.argv[2]); N=3**k
y=np.load(f)
U,V=unpackUV(y[:8*N],N); C=U@V.conj().T; C/=np.linalg.norm(C)
print('rank sv:',np.linalg.svd(C,compute_uv=False)[:4])
r0=qslow(C,k)/np.vdot(C,C).real
print('r(C) slow =',r0,' fast =',r(C,k))
Uq,s,Vh=np.linalg.svd(C); Ur=Uq[:,:2]; Vr=Vh[:2].conj().T
for i in range(k):
    rhoL=red(Ur@Ur.conj().T,i,k); rhoR=red(Vr@Vr.conj().T,i,k)
    wL,vL=np.linalg.eigh(rhoL); wR,vR=np.linalg.eigh(rhoR)
    P=vL[:,1:]@vL[:,1:].conj().T; Q=vR[:,1:]@vR[:,1:].conj().T
    Cc=emb(P,i,k)@C@emb(Q,i,k)
    rc=qslow(Cc,k)/np.vdot(Cc,Cc).real
    print(f'copy {i}: spectra L {wL[::-1]}, R {wR[::-1]}, tau=Tr(PQ)={np.trace(P@Q).real:.4f}, r(adapted)={rc:.6f}, ratio={rc/r0:.4f}, ||Cc||^2={np.vdot(Cc,Cc).real:.4f}')
    b,(Pb,Qb)=best_comp_copy(C,i,k,nstart=6)
    print(f'        best r at copy {i} = {b:.6f}  ratio {b/r0:.4f}')
