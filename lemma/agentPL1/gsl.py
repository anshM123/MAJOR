# C_S = X W_S Y^dag with W_S in SL(2,C) (arbitrary, det=1)
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
d=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); n=d*d
def sl2(p):
    M=np.array([[p[0]+1j*p[1],p[2]+1j*p[3]],[p[4]+1j*p[5],p[6]+1j*p[7]]])
    dt=np.linalg.det(M); return M/np.sqrt(dt)
def obj(p):
    q=p[:4*n]+1j*p[4*n:8*n]; X=q[:2*n].reshape(n,2); Y=q[2*n:].reshape(n,2)
    tot=0
    for k,S in enumerate(['A','B','AB']):
        W=sl2(p[8*n+8*k:8*n+8*k+8]); tot+=ell(X@W@Y.conj().T,d,S)
    s=np.linalg.svd(X@Y.conj().T,compute_uv=False)
    return (tot+2*s[0]*s[1])/(s[0]*s[1])
best=[]
for s in range(starts):
    r=minimize(obj,rng.standard_normal(8*n+24),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
print('GSL d=%d'%d,sorted(best)[:5])
