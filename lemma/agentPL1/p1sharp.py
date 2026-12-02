# Test P1#: m_A(X,Y) >= -2(D^A_X D^A_Y - |a_X^T JJ a_Y|) at d=2 ; m_A = min_W ell_A(X W Y^dag)
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from gu2 import Lmat,Qb,Dx
from scipy.optimize import minimize
d=2; n=4
sy=np.array([[0,-1j],[1j,0]]); J=np.kron(sy,sy)
# two-copy operators on (A B)(A' B') index order a,b,a',b'
I4=np.eye(4)
def swapA():
    P=np.zeros((16,16))
    for a in range(2):
     for b in range(2):
      for a2 in range(2):
       for b2 in range(2):
        P[((a2*2+b)*2+a)*2+b2,((a*2+b)*2+a2)*2+b2]=1
    return P
def swapB():
    P=np.zeros((16,16))
    for a in range(2):
     for b in range(2):
      for a2 in range(2):
       for b2 in range(2):
        P[((a*2+b2)*2+a2)*2+b,((a*2+b)*2+a2)*2+b2]=1
    return P
FA,FB=swapA(),swapB(); I16=np.eye(16)
Pas=(I16-FA)@(I16+FB)/4; Psa=(I16+FA)@(I16-FB)/4
JJ=np.kron(J,J)
def avec(X,P): return np.sqrt(2)*P@np.kron(X[:,0],X[:,1])
def mS(X,Y,S):
    L=Lmat(X,Y,d,S); R=(Qb.conj().T@L@Qb).real; return np.linalg.eigvalsh(R)[0]
def DA(X): return np.linalg.norm(avec(X,Pas))
def DB(X): return np.linalg.norm(avec(X,Psa))
def slackA(X,Y):
    aX,aY=avec(X,Pas),avec(Y,Pas)
    return mS(X,Y,'A')+2*(np.linalg.norm(aX)*np.linalg.norm(aY)-abs(aX@JJ@aY))
def unpack(p):
    q=p[:16]+1j*p[16:]; return q[:8].reshape(4,2),q[8:].reshape(4,2)
if __name__=="__main__":
    rng=np.random.default_rng(0)
    X=rng.standard_normal((4,2))+1j*rng.standard_normal((4,2)); Y=rng.standard_normal((4,2))+1j*rng.standard_normal((4,2))
    beta=X.T@J@Y
    print('check det beta',np.linalg.det(beta), avec(X,Pas)@JJ@avec(Y,Pas)+avec(X,Psa)@JJ@avec(Y,Psa))
    print('check DA^2',DA(X)**2,DAsq(X[:,0].reshape(2,2),X[:,1].reshape(2,2)))
    f=lambda p: slackA(*unpack(p))/(np.linalg.norm(p)**4/4)
    best=[]
    for s in range(12):
        r=minimize(f,rng.standard_normal(32),method='L-BFGS-B',options={'maxiter':3000}); best.append(r.fun)
    print('P1# min normalised slack',sorted(best)[:5])
