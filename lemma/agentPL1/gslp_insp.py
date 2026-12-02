import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
from p1sharp import avec,Pas,Psa,JJ
from conc import cq
d=2; n=4; rng=np.random.default_rng(int(sys.argv[1]))
def sl2(p):
    M=np.array([[p[0]+1j*p[1],p[2]+1j*p[3]],[p[4]+1j*p[5],p[6]+1j*p[7]]]); return M/np.sqrt(np.linalg.det(M))
def parts(p):
    q=p[:4*n]+1j*p[4*n:8*n]; X=q[:2*n].reshape(n,2); Y=q[2*n:].reshape(n,2)
    l=[ell(X@sl2(p[8*n+8*k:8*n+8*k+8])@Y.conj().T,d,S) for k,S in enumerate(['A','B','AB'])]
    return X,Y,l
def obj(p):
    X,Y,l=parts(p); aX,aY,bX,bY=avec(X,Pas),avec(Y,Pas),avec(X,Psa),avec(Y,Psa)
    N=np.linalg.norm(np.concatenate([aX,bX]))*np.linalg.norm(np.concatenate([aY,bY]))
    return (sum(l)+2*(np.linalg.norm(aX)*np.linalg.norm(aY)+np.linalg.norm(bX)*np.linalg.norm(bY)))/N
for s in range(8):
    r=minimize(obj,rng.standard_normal(8*n+24),method='L-BFGS-B',options={'maxiter':4000})
    X,Y,l=parts(r.x); aX,aY,bX,bY=avec(X,Pas),avec(Y,Pas),avec(X,Psa),avec(Y,Psa)
    N=np.linalg.norm(np.concatenate([aX,bX]))*np.linalg.norm(np.concatenate([aY,bY]))
    pA=aX@JJ@aY; pB=bX@JJ@bY
    cx=cq(X[:,0].reshape(2,2),X[:,1].reshape(2,2)); cy=cq(Y[:,0].reshape(2,2),Y[:,1].reshape(2,2))
    print('slk %.1e'%r.fun,' lA %.3f lB %.3f lAB %.3f'%tuple(np.array(l)/N),' P1A %.3f P1B %.3f'%(-2*np.linalg.norm(aX)*np.linalg.norm(aY)/N,-2*np.linalg.norm(bX)*np.linalg.norm(bY)/N),
          ' -2|pA+pB| %.3f |pA| %.3f |pB| %.3f'%(-2*abs(pA+pB)/N,abs(pA)/N,abs(pB)/N),' conc A %.3f B %.3f'%(-2*cx['cA']*cy['cA']/N,-2*cx['cB']*cy['cB']/N))
