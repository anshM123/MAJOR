# f_S(X,Y) = inf_{W in SL2} ell_S(X W Y^dag), compare with P1 bound and with d=2 closed forms
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from scipy.optimize import minimize
from p1sharp import avec,Pas,Psa,JJ,J
d=2; n=4
def sl2(p):
    M=np.array([[p[0]+1j*p[1],p[2]+1j*p[3]],[p[4]+1j*p[5],p[6]+1j*p[7]]]); return M/np.sqrt(np.linalg.det(M))
def fS(X,Y,S,rng,starts=12):
    best=9e9
    for s in range(starts):
        r=minimize(lambda p: ell(X@sl2(p)@Y.conj().T,d,S),rng.standard_normal(8),method='BFGS',options={'gtol':1e-10,'maxiter':3000})
        best=min(best,r.fun)
    return best
rng=np.random.default_rng(11)
for t in range(8):
    X=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2)); Y=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2))
    aX,aY,bX,bY=avec(X,Pas),avec(Y,Pas),avec(X,Psa),avec(Y,Psa)
    fa,fb,fab=[fS(X,Y,S,rng) for S in ['A','B','AB']]
    DD=np.linalg.norm(np.concatenate([aX,bX]))*np.linalg.norm(np.concatenate([aY,bY]))
    pA=aX@JJ@aY; pB=bX@JJ@bY
    print('fA %.4f P1 %.4f | fB %.4f P1 %.4f | fAB %.4f -2|pA+pB| %.4f | GSL slack %.4f'%(fa,-2*np.linalg.norm(aX)*np.linalg.norm(aY),fb,-2*np.linalg.norm(bX)*np.linalg.norm(bY),fab,-2*abs(pA+pB),fa+fb+fab+2*DD),
          ' |pA| %.3f |pB| %.3f'%(abs(pA),abs(pB)))
