# generalised phases: C_S = X W_S Y^dag with arbitrary 2x2 unitaries W_S
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
from scipy.linalg import expm
d=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); n=d*d
def herm(p): H=np.array([[p[0],p[1]+1j*p[2]],[p[1]-1j*p[2],p[3]]]); return H
def unpack(p):
    q=p[:4*n]+1j*p[4*n:8*n]; X=q[:2*n].reshape(n,2); Y=q[2*n:].reshape(n,2)
    Ws=[expm(1j*herm(p[8*n+4*k:8*n+4*k+4])) for k in range(3)]
    return X,Y,Ws
def obj(p):
    X,Y,Ws=unpack(p)
    tot=0
    for S,W in zip(['A','B','AB'],Ws):
        tot+=ell(X@W@Y.conj().T,d,S)
    s=np.linalg.svd(X@Y.conj().T,compute_uv=False)
    N=np.linalg.norm(X)**2*np.linalg.norm(Y)**2
    return (tot+2*s[0]*s[1])/N
best=[]
for s in range(starts):
    r=minimize(obj,rng.standard_normal(8*n+12),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
print('GU d=%d'%d,sorted(best)[:5])
