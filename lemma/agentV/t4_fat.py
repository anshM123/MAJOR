# T4: sharp test near r=0 with FULL local support at every copy.
# Minimise r(C) subject to nu3(range), nu3(co-range) >= eps at every copy (SLSQP), then test
# adapted and optimised compressions at the constrained minimiser.
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import MinMax
from scipy.optimize import minimize
k=int(sys.argv[1]); nrun=int(sys.argv[2]); seed=int(sys.argv[3]); epss=[float(x) for x in sys.argv[4].split(',')]
rng=np.random.default_rng(seed); N=3**k
def nu3jac(x):
    U,V=unpackUV(x,N); rows=[]
    for side in (0,1):
        pass
    out=[]
    for i in range(k):
        for side in (0,1):
            M=U if side==0 else V
            G=np.linalg.inv(M.conj().T@M); Pi=M@G@M.conj().T
            w,v=np.linalg.eigh(red(Pi,i,k)); vv=v[:,0]
            Ev=np.outer(vv,vv.conj())
            Gr=2*(np.eye(N)-Pi)@emb(Ev,i,k)@M@G
            gz=np.zeros((2,N,2),complex); gz[side]=Gr
            g=gz.ravel(); out.append(np.concatenate([g.real,g.imag]))
    return np.array(out)
def nu3s(x):
    U,V=unpackUV(x,N)
    Qu,_=np.linalg.qr(U); Qv,_=np.linalg.qr(V)
    out=[]
    for i in range(k):
        out.append(np.linalg.eigvalsh(red(Qu@Qu.conj().T,i,k))[0])
        out.append(np.linalg.eigvalsh(red(Qv@Qv.conj().T,i,k))[0])
    return np.array(out)
for run in range(nrun):
    x=rng.standard_normal(8*N)
    for eps in epss:
        cons={'type':'ineq','fun':lambda x,eps=eps: nu3s(x)-eps,'jac':nu3jac}
        res=minimize(lambda x: rgrad_UV(x,k), x, jac=True, method='SLSQP', constraints=[cons],
                     options={'maxiter':3000,'ftol':1e-14})
        x=res.x
        U,V=unpackUV(x,N); C=U@V.conj().T; C/=np.linalg.norm(C)
        r0=r(C,k); ad=np.array(adapted_r(C,k))
        mm=MinMax(k,rng,nrand=6); bv=np.array([v for v,_ in mm.value(C,nrand=6)])
        mq=MinMax(k,rng,pqeq=True,nrand=6); bq=np.array([v for v,_ in mq.value(C,nrand=6)])
        nu=nu3s(x)
        print(f"run {run} eps={eps:.0e}: success={res.success} r={r0:.4e} r/eps={r0/eps:.3f} min nu3={nu.min():.2e} "
              f"adapted/r={np.array2string(ad/r0,precision=4)} best/r={np.array2string(bv/r0,precision=4)} PQ-eq best/r={np.array2string(bq/r0,precision=4)}",flush=True)
        np.save(f'fat_k{k}_s{seed}_run{run}_eps{eps:.0e}.npy',C)
