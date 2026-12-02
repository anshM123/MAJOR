import numpy as np, sys
sys.path.insert(0,'.')
from core import *
from scipy.optimize import minimize
def nrm(X): return X/np.linalg.norm(X)
def unpack(p,cu,cv):
    p=p[:36]+1j*p[36:]
    M=[p[9*k:9*k+9].reshape(3,3) for k in range(4)]
    U0=nrm(M[0]); W=M[1]-np.vdot(U0,M[1])*U0; W=nrm(W); U1=cu*U0+np.sqrt(1-cu*cu)*W
    V0=nrm(M[2]); W=M[3]-np.vdot(V0,M[3])*V0; W=nrm(W); V1=cv*V0+np.sqrt(1-cv*cv)*W
    return U0,U1,V0,V1
if __name__=="__main__":
    which=sys.argv[1]; starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
    f={'ah':ahslack,'h':hslack}[which]
    for cu,cv in [(0,0),(0.5,0),(0.5,0.5),(0.8,0.3),(0.9,0.9),(0.5,-0.5)]:
        best=9;bp=None
        for k in range(starts):
            r=minimize(lambda p:f(*unpack(p,cu,cv)),rng.standard_normal(72),method='L-BFGS-B',options={'maxiter':4000})
            if r.fun<best: best=r.fun;bp=r.x
        print(which,cu,cv,'min slack',best,flush=True)
        np.save('best2_%s_%g_%g.npy'%(which,cu,cv),bp)
