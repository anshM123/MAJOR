import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
from scipy.optimize import minimize
def unpack(p):
    q=p[:16]+1j*p[16:]; return q[:8].reshape(4,2),q[8:].reshape(4,2)
def run(slack,nstart=10,seed=0,maxiter=3000,verbose=True):
    rng=np.random.default_rng(seed); res=[]
    def obj(p):
        X,Y=unpack(p); return slack(X,Y)/(nrm(X)**2*nrm(Y)**2)
    for s in range(nstart):
        r=minimize(obj,rng.standard_normal(32),method='L-BFGS-B',options={'maxiter':maxiter}); res.append((r.fun,r.x))
    res.sort(key=lambda t:t[0])
    if verbose: print([float('%.2e'%v) for v,_ in res[:6]])
    return res
