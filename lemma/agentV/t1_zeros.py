# T1: zeros of r (t=1/2) from random starts; local spectra; ratio of adapted / best compression to r(C)
# for random rank-2 perturbations C = (F+eps F1)(A+eps A1)^* of the zero.
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
k=int(sys.argv[1]); nz=int(sys.argv[2]); ndir=int(sys.argv[3]); seed=int(sys.argv[4])
rng=np.random.default_rng(seed); N=3**k
zs=[]
for z in range(nz):
    val,C,x=minimise_r(k,rng=rng,iters=20000)
    sp=local_spectra(C,k)
    print(f"zero {z}: r={val:.2e}  nu3 (range,corange) per copy:",
          ' '.join(f"({a[2]:.1e},{b[2]:.1e})/nu2({a[1]:.2f},{b[1]:.2f})" for a,b in sp),flush=True)
    zs.append((val,x))
np.save(f'zeros_k{k}_s{seed}.npy',np.array([x for v,x in zs]))
for z,(val,x) in enumerate(zs):
    U,V=unpackUV(x,N)
    for j in range(ndir):
        for eps in (1e-2,1e-3):
            U1=rng.standard_normal(U.shape)+1j*rng.standard_normal(U.shape)
            V1=rng.standard_normal(V.shape)+1j*rng.standard_normal(V.shape)
            C=(U+eps*np.linalg.norm(U)*U1/np.linalg.norm(U1))@(V+eps*np.linalg.norm(V)*V1/np.linalg.norm(V1)).conj().T
            r0=r(C,k); ad=adapted_r(C,k); bc=[best_comp_copy(C,i,k,nstart=1,rng=rng)[0] for i in range(k)]
            print(f"  z{z} d{j} eps={eps:.0e} r={r0:.3e} adapted/r=",np.array2string(np.array(ad)/r0,precision=3),
                  " best/r=",np.array2string(np.array(bc)/r0,precision=3),flush=True)
