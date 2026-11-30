# PPT relaxation: symmetric mu on levels k, with lambda (Phi+ pattern of x (x) ybar) >= 0 at local dim d.
# lambda level c total: lambda_c = sum_{j>=c} (-1)^{j-c} C(j,c) * E[C(c_rand, j)],  E[C(c,j)] = d^-j S_j
import numpy as np
from scipy.optimize import linprog
from math import comb
def kraw(n,j,b): return sum((-1)**t*comb(b,t)*comb(n-b,j-t) for t in range(j+1))
def run(n, d):
    # variables w_k (mass at level k). S_j = sum_k w_k kraw(n,j,k)
    Sj = np.array([[kraw(n,j,k) for k in range(n+1)] for j in range(n+1)], float)  # S_j = Sj[j] @ w
    # lambda_c = sum_j (-1)^{j-c} C(j,c) d^-j S_j  >= 0
    L = np.array([sum((-1)**(j-c)*comb(j,c)*d**(-j)*Sj[j] for j in range(c, n+1)) for c in range(n+1)])
    obj = Sj[0] - Sj[1] + Sj[2]
    A_ub = np.vstack([-L, -Sj[1:]]); b_ub = np.zeros(A_ub.shape[0])
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=np.ones((1,n+1)), b_eq=[1], bounds=[(0,None)]*(n+1))
    w = res.x
    return 1 - res.fun, w, [Sj[j]@w/comb(n,j) for j in range(n+1)]
for n in (4,5,6):
    for d in (2,3,4,5,6,10,100,1e6):
        v, w, mh = run(n,d); print(n, d, "max S1-S2 =", round(v,5), " muhat by level:", np.round(mh,4))
