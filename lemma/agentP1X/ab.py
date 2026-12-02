import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
rng=np.random.default_rng(4)
E=np.kron(eps,eps)
def swapAB(X): return ten(X).transpose(1,0,2).reshape(4,2)
def ellAB(X,Y):
    C=X@Y.conj().T; T=C.reshape(2,2,2,2); a=np.einsum('aiaj->ij',T); b=np.einsum('iaja->ij',T)
    return nrm(C)**2-nrm(a)**2-nrm(b)**2+abs(np.trace(C))**2
rows=[];rhs=[]
for it in range(10):
    X,Y=rnd(rng),rnd(rng)
    print('P1xB vs P1xA(swapped): %.10f %.10f'%(p1xB(X,Y),p1xA(swapAB(X),swapAB(Y))), '  ellAB=<N,N^T>:',np.isclose(ellAB(X,Y),np.vdot(X.T@E@Y,(X.T@E@Y).T).real)) if it<3 else None
    rows.append([dp(Tm(X,X),Tm(Y,Y)),dp(Sm(X,X),Sm(Y,Y))]); rhs.append(np.linalg.det(X.T@E@Y))
cf=np.linalg.lstsq(np.array(rows),np.array(rhs),rcond=None); print('det beta = a<T,T>+b<S,S>: a,b=',np.round(cf[0],10),' resid',cf[1])
# GSL' assembly check on random points: P1xA + P1xB + AB bound
from scipy.optimize import minimize
def sl2(p):
    M=np.array([[p[0]+1j*p[1],p[2]+1j*p[3]],[p[4]+1j*p[5],p[6]+1j*p[7]]]); return M/np.sqrt(np.linalg.det(M))
def gslp(p):
    q=p[:16]+1j*p[16:32]; X=q[:8].reshape(4,2); Y=q[8:].reshape(4,2)
    WA,WB,WAB=[sl2(p[32+8*k:40+8*k]) for k in range(3)]
    tot=ellA(X@WA,Y)+ellB(X@WB,Y)+ellAB(X@WAB,Y)
    rhs=-0.5*(nrm(Tm(X,X))*nrm(Tm(Y,Y))+nrm(Sm(X,X))*nrm(Sm(Y,Y)))
    return (tot-rhs)/(nrm(X)**2*nrm(Y)**2)
best=[]
for s in range(6):
    r=minimize(gslp,rng.standard_normal(56),method='L-BFGS-B',options={'maxiter':4000}); best.append(r.fun)
print("GSL' (d=2) min normalised slack",sorted(best))
