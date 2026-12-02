# d=2, n=3: per-pair claim |tau|^2 <= 2||sym M01||^2 + ||M00||^2 + ||M11||^2, M_kl = X_k^T (eps x eps) X_l (pair jk, X as (jk) x (l))
import numpy as np
from scipy.optimize import minimize
eps=np.array([[0.,1.],[-1.,0.]]); J=np.kron(eps,eps); E=np.kron(J,eps)
def mats(x0,x1,pair):
    l=[j for j in range(3) if j not in pair][0]
    def R(x): return np.moveaxis(x.reshape(2,2,2),l,2).reshape(4,2)
    X=[R(x0),R(x1)]
    return [[X[k].T@J@X[m] for m in range(2)] for k in range(2)]
def slack(p,pair):
    x0=p[:8]+1j*p[8:16]; x1=p[16:24]+1j*p[24:]
    M=mats(x0,x1,pair); tau=x0@E@x1
    S=(M[0][1]+M[0][1].T)/2
    return (2*np.linalg.norm(S)**2+np.linalg.norm(M[0][0])**2+np.linalg.norm(M[1][1])**2-abs(tau)**2)/(np.linalg.norm(x0)**2*np.linalg.norm(x1)**2)
rng=np.random.default_rng(0)
for pair in [(0,1),(0,2),(1,2)]:
    b=min(minimize(slack,rng.standard_normal(32),args=(pair,)).fun for _ in range(10)); print(pair,'min per-pair slack',b)
# full purity form
def full(p):
    return sum(slack(p,pr) for pr in [(0,1),(0,2),(1,2)])-0  # sum_p (...) - 3|tau|^2 normalised
b=min(minimize(full,rng.standard_normal(32)).fun for _ in range(10)); print('sum over pairs min',b)
