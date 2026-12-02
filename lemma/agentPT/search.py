import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); d=int(sys.argv[2]); seed=int(sys.argv[3]); starts=int(sys.argv[4]); maxit=int(sys.argv[5]) if len(sys.argv)>5 else 2000
init=sys.argv[6] if len(sys.argv)>6 else 'rand'
MODE[0]=sys.argv[7] if len(sys.argv)>7 else 'slack'
if len(sys.argv)>8: TAU[0]=float(sys.argv[8])
OUT=sys.argv[9] if len(sys.argv)>9 else None
D=d**n; rng=np.random.default_rng(seed)
def unpack(p):
    z=p[:4*D]+1j*p[4*D:]; return z[:2*D].reshape(D,2), z[2*D:].reshape(D,2)
def fg(p):
    X,Y=unpack(p)
    try: L,gX,gY=loss_grad(X,Y,n,d)
    except Exception: return 1e3, np.zeros_like(p)
    if not np.isfinite(L): return 1e3,np.zeros_like(p)
    g=np.concatenate([gX.reshape(-1),gY.reshape(-1)]); return L, np.concatenate([g.real,g.imag])
def sparse_init():
    # random qubit-ish product-span-like start: sums of few product vectors
    def pv():
        v=np.ones(1,complex)
        for j in range(n): v=np.kron(v,rng.standard_normal(d)+1j*rng.standard_normal(d))
        return v
    X=np.stack([pv()+0.3*pv(),pv()+0.3*pv()],1); Y=np.stack([pv()+0.3*pv(),pv()+0.3*pv()],1)
    z=np.concatenate([X.reshape(-1),Y.reshape(-1)]); return np.concatenate([z.real,z.imag])
worst=9
for t in range(starts):
    t0=time.time()
    p0=rng.standard_normal(8*D) if init=='rand' else (sparse_init() if init=='sparse' else np.load(init)+(1e-3*rng.standard_normal(8*D) if t>0 else 0))
    res=minimize(fg,p0,jac=True,method='L-BFGS-B',options={'maxiter':maxit})
    X,Y=unpack(res.x); I=info(X,Y,n,d); worst=min(worst,I['slack'])
    sv=np.linalg.svd(X@Y.conj().T,compute_uv=False)
    print('n=%d d=%d s%d lmin/q=%.5f slack=%.6f q/mu=%.4f A/mu=%.4f Rev=%s sv2/sv1=%.3g it=%d %.0fs'%(n,d,t,I['ratio'],I['slack'],I['q'],I['A'],np.round(I['Rev'],3),sv[1]/sv[0],res.nit,time.time()-t0),flush=True)
    if OUT: np.save(OUT,res.x)
    if I['slack']<-1e-5: np.save(f'viol_n{n}_d{d}_{seed}_{t}_{MODE[0]}.npy',res.x)
print('WORST',worst)
