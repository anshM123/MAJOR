# T5: k=4 tests: random C; zeros (from random starts) and their rank-2 perturbations.
import numpy as np, sys, time
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import MinMax
k=4; N=81; rng=np.random.default_rng(int(sys.argv[1])); nrand=int(sys.argv[2]); nz=int(sys.argv[3])
def report(tag,C):
    C=C/np.linalg.norm(C); r0=r(C,k); ad=np.array(adapted_r(C,k))
    mm=MinMax(k,rng,nrand=3); bv=np.array([v for v,_ in mm.value(C,nrand=3)])
    print(f"{tag}: r={r0:.4e} adapted/r={np.array2string(ad/r0,precision=4)} best/r={np.array2string(bv/r0,precision=4)}",flush=True)
t0=time.time()
for j in range(nrand):
    report(f"random {j}",rand_rank2(N,rng))
print('time',time.time()-t0,flush=True)
for z in range(nz):
    val,C,x=minimise_r(k,rng=rng,iters=20000)
    sp=local_spectra(C,k)
    print(f"zero {z}: r={val:.2e} nu2,nu3 per copy:",' '.join(f"[{a[1]:.2f},{a[2]:.0e}|{b[1]:.2f},{b[2]:.0e}]" for a,b in sp),flush=True)
    np.save(f'zero_k4_{z}.npy',x)
    U,V=unpackUV(x,N)
    for j in range(2):
        for eps in (1e-2,1e-3):
            U1=rng.standard_normal(U.shape)+1j*rng.standard_normal(U.shape); V1=rng.standard_normal(V.shape)+1j*rng.standard_normal(V.shape)
            C=(U+eps*np.linalg.norm(U)*U1/np.linalg.norm(U1))@(V+eps*np.linalg.norm(V)*V1/np.linalg.norm(V1)).conj().T
            report(f"  zero {z} dir {j} eps={eps:.0e}",C)
