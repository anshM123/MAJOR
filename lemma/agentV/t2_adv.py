# T2: adversarial search for violations of the ADAPTED compression lemma.
# mode near: C = (U+eps U1)(V+eps V1)^*, (U,V) a zero; maximise R = min_i r(adapt_i C)/r(C) over (U1,V1).
# mode free: maximise R over C = U V^* directly.
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from scipy.optimize import minimize
k=int(sys.argv[1]); mode=sys.argv[2]; nrun=int(sys.argv[3]); seed=int(sys.argv[4]); eps=float(sys.argv[5]) if len(sys.argv)>5 else 1e-3
rng=np.random.default_rng(seed); N=3**k
def Cof(y,base):
    if mode=='near':
        U,V=unpackUV(base,N); U1,V1=unpackUV(y,N)
        U1=U1/np.linalg.norm(U1)*np.linalg.norm(U); V1=V1/np.linalg.norm(V1)*np.linalg.norm(V)
        return (U+eps*U1)@(V+eps*V1).conj().T
    U,V=unpackUV(y,N); return U@V.conj().T
def R(y,base):
    C=Cof(y,base); r0=r(C,k)
    return min(adapted_r(C,k))/r0
if mode=='near':
    zs=np.load(sys.argv[6]) if len(sys.argv)>6 else None
for run in range(nrun):
    if mode=='near':
        if zs is not None: base=zs[run%len(zs)]
        else: base=minimise_r(k,rng=rng,iters=20000)[2]
    else: base=None
    y0=rng.standard_normal(8*N)
    f=lambda y:-R(y,base)
    res=minimize(f,y0,method='L-BFGS-B',options={'maxiter':300,'eps':1e-7})
    C=Cof(res.x,base); r0=r(C,k); ad=np.array(adapted_r(C,k))
    bc=np.array([best_comp_copy(C,i,k,nstart=2,rng=rng)[0] for i in range(k)])
    sp=local_spectra(C,k)
    print(f"run {run}: start R={-f(y0):.3f} -> maxR={-res.fun:.4f}  r={r0:.3e} adapted/r={np.array2string(ad/r0,precision=4)} best/r={np.array2string(bc/r0,precision=4)}",
          "nu3:",' '.join(f"({a[2]:.1e},{b[2]:.1e})" for a,b in sp),flush=True)
    np.save(f'adv_{mode}_k{k}_s{seed}_run{run}.npy',np.concatenate([res.x] + ([base] if base is not None else [])))
