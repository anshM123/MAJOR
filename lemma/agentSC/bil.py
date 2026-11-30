# Bilinear certificate test: B(X1,X2) = sum_J k_J <Tr_J X1, Tr_J X2>, k_empty=0, k_i=1, k_J free (|J|>=2).
# compute sup over unit x,y',x',y of |B(x y'^dag, x' y^dag)|  (need <= 1)
import sys, itertools, numpy as np
from scipy.optimize import minimize
def ptr(C, J, n, d):
    T = C.reshape([d]*(2*n))
    for j in sorted(J, reverse=True):
        m = T.ndim//2; T = np.trace(T, axis1=j, axis2=j+m)
    return T
def Bval(X1, X2, k, n, d):
    s = 0
    for J, kj in k.items():
        if kj != 0:
            s += kj*np.vdot(ptr(X1, J, n, d), ptr(X2, J, n, d))
    return s
def supB(k, n, d, starts=20, seed=0):
    D = d**n; rng = np.random.default_rng(seed); best = (0, None)
    def f(z):
        v = [(z[2*i*D:(2*i+1)*D] + 1j*z[(2*i+1)*D:(2*i+2)*D]) for i in range(4)]
        v = [w/np.linalg.norm(w) for w in v]
        return -abs(Bval(np.outer(v[0], v[1].conj()), np.outer(v[2], v[3].conj()), k, n, d))
    for s in range(starts):
        r = minimize(f, rng.standard_normal(8*D), method='L-BFGS-B', options={'maxiter':3000})
        if -r.fun > best[0]: best = (-r.fun, r.x)
    return best
if __name__ == "__main__":
    n, d = int(sys.argv[1]), int(sys.argv[2]); kk = [float(a) for a in sys.argv[3:]]  # k by |J| for |J|>=2
    k = {}
    for r in range(1, n+1):
        for J in itertools.combinations(range(n), r):
            k[J] = 1.0 if r == 1 else kk[r-2]
    print(n, d, kk, "sup|B| =", round(supB(k, n, d)[0], 6))
