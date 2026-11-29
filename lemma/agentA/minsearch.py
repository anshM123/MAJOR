import sys, numpy as np
from scipy.optimize import minimize
from lib import Pmap
n=int(sys.argv[1]); sign=int(sys.argv[2]); trials=int(sys.argv[3])
N=3**n; rng=np.random.default_rng(1)
def obj(x):
    u=x[:N]; v=x[N:]
    return v@Pmap(np.outer(u,u),n,sign)@v/(u@u)/(v@v)
best=1e9
for t in range(trials):
    r=minimize(obj,rng.standard_normal(2*N),method='BFGS')
    best=min(best,r.fun)
print(n,sign,'min f/(|u|^2|v|^2) ~',best)
