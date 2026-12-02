# GSL': C_S = X W_S Y^dag, W_S in SL(2), RHS = -2(D^A D^A + D^B D^B)
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
d=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); n=d*d
def sl2(p):
    M=np.array([[p[0]+1j*p[1],p[2]+1j*p[3]],[p[4]+1j*p[5],p[6]+1j*p[7]]]); return M/np.sqrt(np.linalg.det(M))
def obj(p):
    q=p[:4*n]+1j*p[4*n:8*n]; X=q[:2*n].reshape(n,2); Y=q[2*n:].reshape(n,2)
    tot=0
    for k,S in enumerate(['A','B','AB']):
        W=sl2(p[8*n+8*k:8*n+8*k+8]); tot+=ell(X@W@Y.conj().T,d,S)
    U0,U1=X[:,0].reshape(d,d),X[:,1].reshape(d,d); V0,V1=Y[:,0].reshape(d,d),Y[:,1].reshape(d,d)
    DA=np.sqrt(DAsq(U0,U1)*DAsq(V0,V1)); DB=np.sqrt(DBsq(U0,U1)*DBsq(V0,V1))
    s=np.linalg.svd(X@Y.conj().T,compute_uv=False)
    return (tot+2*(DA+DB))/(s[0]*s[1])
best=[]
for s in range(starts):
    r=minimize(obj,rng.standard_normal(8*n+24),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
print("GSL' d=%d"%d,sorted(best)[:5])
