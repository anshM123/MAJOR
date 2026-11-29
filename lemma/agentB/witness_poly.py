# take the n=4 plane minimiser at t=(.7,.3,.3,.3) and evaluate its multi-affine polynomial in r at other points
import numpy as np,sys,itertools
sys.path.insert(0,'.')
from plane2 import qval
from scipy.optimize import minimize as smin
rng=np.random.default_rng(9)
ts=[0.7,0.3,0.3,0.3]; N=16
f=lambda x: qval(x[:N]/np.linalg.norm(x[:N]),x[N:]/np.linalg.norm(x[N:]),ts,1)
best=None
for r in range(10):
    res=smin(f,rng.standard_normal(2*N),method='BFGS',options={'gtol':1e-12})
    if best is None or res.fun<best.fun: best=res
x=best.x; u=x[:N]/np.linalg.norm(x[:N]); v=x[N:]/np.linalg.norm(x[N:])
# coefficients of polynomial in r: value(t)/2 with r=1-2t; fit by evaluating at r in {0,1}^4 (multi-affine)
coef={}
for S in itertools.product([0,1],repeat=4):
    # Mobius: value at r = indicator
    pass
vals={}
for R in itertools.product([0.,1.],repeat=4):
    t=[(1-r)/2 for r in R]; vals[R]=qval(u,v,t,1)/2
for S in itertools.product([0,1],repeat=4):
    c=0
    for R in itertools.product([0,1],repeat=4):
        if all(R[i]<=S[i] for i in range(4)):
            c+=(-1)**(sum(S)-sum(R))*vals[tuple(float(x) for x in R)]
    if abs(c)>1e-9: print('r^',S,round(c,6))
