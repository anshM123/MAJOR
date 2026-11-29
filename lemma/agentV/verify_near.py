import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
f=sys.argv[1]; k=int(sys.argv[2]); eps=float(sys.argv[3]); N=3**k
y=np.load(f); d=y[:8*N]; base=y[8*N:]
U,V=unpackUV(base,N); U1,V1=unpackUV(d,N)
U1=U1/np.linalg.norm(U1)*np.linalg.norm(U); V1=V1/np.linalg.norm(V1)*np.linalg.norm(V)
for e in [eps*4,eps*2,eps,eps/2,eps/4,eps/16]:
    C=(U+e*U1)@(V+e*V1).conj().T; C/=np.linalg.norm(C)
    r0=qslow(C,k); ad=np.array(adapted_r(C,k))
    sp=local_spectra(C,k)
    bc=[best_comp_copy(C,i,k,nstart=3)[0] for i in range(k)]
    print(f'eps={e:.2e} r={r0:.4e} adapted/r={np.array2string(ad/r0,precision=5)} best/r={np.array2string(np.array(bc)/r0,precision=4)} spectra:',
          ' '.join(f'[{a[0]:.3f},{a[1]:.3f},{a[2]:.1e}|{b[0]:.3f},{b[1]:.3f},{b[2]:.1e}]' for a,b in sp))
