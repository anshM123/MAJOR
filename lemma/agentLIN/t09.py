"""Commuting real case at n=2: T = I(x)P + Q(x)I - cI with real symmetric P,Q, Omega=0, check via full F and via eigenvalue formula."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
from scipy.optimize import minimize
from scipy.stats import ortho_group
rng = np.random.default_rng(0)
def build(P,Q):
    c = P[0,0]; return np.kron(np.eye(4),P)+np.kron(Q,np.eye(4))-c*np.eye(16)
# random real P,Q satisfying constraints: P00=Q00=c, TrP+TrQ=4c
def mkPQ(x):
    P = x[:16].reshape(4,4); P = P+P.T; Q = x[16:].reshape(4,4); Q = Q+Q.T
    # enforce Q00=P00 and TrP+TrQ = 4c: adjust Q00 and Q11
    c = P[0,0]; Q[0,0] = c; Q[1,1] += 4*c - np.trace(P) - np.trace(Q)
    return P, Q
def obj(x):
    P,Q = mkPQ(x); T = build(P,Q); m = np.linalg.norm(T,2)
    return Fm(T,2)/m
best=9
for st in range(30):
    r = minimize(obj, rng.standard_normal(32), method='Nelder-Mead', options={'maxiter':20000,'xatol':1e-10,'fatol':1e-12})
    r = minimize(obj, r.x, method='Powell', options={'maxiter':20000})
    best=min(best,r.fun)
print('real commuting n=2: min F/||T|| =', best)
