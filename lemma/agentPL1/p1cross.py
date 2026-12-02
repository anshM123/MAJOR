# Test P1x: ell_A(X Y^dag) >= -2 D^A_X D^A_Y + 2 |b_X^T JJ b_Y|   (d=2), b = sa-component of Lambda^2
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
from p1sharp import avec,Pas,Psa,JJ
d=2; n=4; rng=np.random.default_rng(int(sys.argv[1]))
def unpack(p):
    q=p[:16]+1j*p[16:]; return q[:8].reshape(4,2),q[8:].reshape(4,2)
def slk(p):
    X,Y=unpack(p); C=X@Y.conj().T
    aX,aY,bX,bY=avec(X,Pas),avec(Y,Pas),avec(X,Psa),avec(Y,Psa)
    s=ell(C,d,'A')+2*np.linalg.norm(aX)*np.linalg.norm(aY)-2*abs(bX@JJ@bY)
    N=np.linalg.norm(np.concatenate([aX,bX]))*np.linalg.norm(np.concatenate([aY,bY]))
    return s/N
def slkB(p):
    X,Y=unpack(p); C=X@Y.conj().T
    aX,aY,bX,bY=avec(X,Pas),avec(Y,Pas),avec(X,Psa),avec(Y,Psa)
    s=ell(C,d,'B')+2*np.linalg.norm(bX)*np.linalg.norm(bY)-2*abs(aX@JJ@aY)
    N=np.linalg.norm(np.concatenate([aX,bX]))*np.linalg.norm(np.concatenate([aY,bY]))
    return s/N
for f,name in [(slk,'P1x_A'),(slkB,'P1x_B')]:
    best=[]
    for s in range(15):
        r=minimize(f,rng.standard_normal(32),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
    print(name,sorted(best)[:6])
