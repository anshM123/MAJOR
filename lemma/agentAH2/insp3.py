import numpy as np,sys
sys.argv=['x','2','11']
sys.path.insert(0,'.')
import data2
from data2 import *
from scipy.optimize import minimize
rng=np.random.default_rng(11)
for k in range(3):
    r=minimize(obj,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':5000})
    M=unpack(r.x); M=[X/np.linalg.norm(X) for X in M]; U0,U1,V0,V1=M
    print('slack',r.fun,'parts',np.round(parts(*M),4))
    for nm,X in zip(['U0','U1','V0','V1'],M): print(nm,'sv',np.round(np.linalg.svd(X,compute_uv=False),4))
    G=np.array([[np.vdot(X,Y) for Y in M] for X in M]); print('|Gram|\n',np.round(abs(G),3))
    f=fsg(U0,V1,U1,V0); print('zeta A,B,AB,L',np.round([f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1],f@[1,0,0,-1]],4))
