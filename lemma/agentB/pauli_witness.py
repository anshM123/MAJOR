import numpy as np,sys,itertools
sys.path.insert(0,'.')
from plane2 import qval,setup
from scipy.optimize import minimize as smin
rng=np.random.default_rng(9)
ts=[0.7,0.3,0.3,0.3]; n=4; N=16
f=lambda x: qval(x[:N]/np.linalg.norm(x[:N]),x[N:]/np.linalg.norm(x[N:]),ts,1)
best=None
for r in range(10):
    res=smin(f,rng.standard_normal(2*N),method='BFGS',options={'gtol':1e-12})
    if best is None or res.fun<best.fun: best=res
x=best.x; u=x[:N]/np.linalg.norm(x[:N]); v=x[N:]/np.linalg.norm(x[N:])
print('q/2=',best.fun/2)
Ps,labs=setup(n); C=np.outer(u,v)+np.outer(v,u)
cP=np.einsum('pij,ij->p',Ps,C)/16
name='IZXJ'
idx=np.argsort(-np.abs(cP))
for i in idx[:20]:
    if abs(cP[i])>1e-6: print(''.join(name[l] for l in labs[i]),round(cP[i],5))
