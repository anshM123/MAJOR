# Export the adapted-compression counterexample (k=2, eps=1e-3) to a plain-text file, and re-verify from the file.
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
k=2; N=9; y=np.load('adv_near_k2_s0_run1.npy'); d=y[:8*N]; base=y[8*N:]
U,V=unpackUV(base,N); U1,V1=unpackUV(d,N)
U1=U1/np.linalg.norm(U1)*np.linalg.norm(U); V1=V1/np.linalg.norm(V1)*np.linalg.norm(V)
eps=1e-3; F=U+eps*U1; A=V+eps*V1; C=F@A.conj().T; s=np.linalg.norm(C); F/=np.sqrt(s); A/=np.sqrt(s); C=F@A.conj().T
with open('cex_adapted_k2.txt','w') as fh:
    fh.write('# C = F A^*, k=2, d=3, rows/cols index a1*3+a2. Columns: Re F[:,0] Im F[:,0] Re F[:,1] Im F[:,1] Re A[:,0] Im A[:,0] Re A[:,1] Im A[:,1]\n')
    for j in range(N):
        fh.write(' '.join(f'{v:+.17e}' for v in [F[j,0].real,F[j,0].imag,F[j,1].real,F[j,1].imag,A[j,0].real,A[j,0].imag,A[j,1].real,A[j,1].imag])+'\n')
M=np.loadtxt('cex_adapted_k2.txt'); F2=M[:,0:4:2]+1j*M[:,1:4:2]; A2=M[:,4:8:2]+1j*M[:,5:8:2]; C2=F2@A2.conj().T
r0=qslow(C2,k)/np.vdot(C2,C2).real
print('r(C) =',r0)
for i in range(k):
    P,Q=adapted_PQ(C2,i,k); Cc=emb(P,i,k)@C2@emb(Q,i,k)
    print(f'copy {i}: r(adapted)={qslow(Cc,k)/np.vdot(Cc,Cc).real:.6e}  ratio={qslow(Cc,k)/np.vdot(Cc,Cc).real/r0:.5f}; spectra',[np.round(w,8) for w in local_spectra(C2,k)[i]])
