# adversarial: maximise (sum_pm ||V^T G V|| - ||G||)/||G|| over G for the explicit two-point construction
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
from twopoint import twopoint
def f(p):
    A=(p[:9]+1j*p[9:]).reshape(3,3); G=A+A.T
    Vp,Vm=twopoint(G); return -(np.linalg.norm(Vp.T@G@Vp)+np.linalg.norm(Vm.T@G@Vm)-np.linalg.norm(G))/np.linalg.norm(G)
rng=np.random.default_rng(0); best=[]
for s in range(20):
    r=minimize(f,rng.standard_normal(18),method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-12}); best.append(-r.fun)
print('max relative excess over 20 starts:',max(best))
