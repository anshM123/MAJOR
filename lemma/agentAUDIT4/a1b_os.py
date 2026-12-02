"""Cor OS1 adversarial search restricted to equal-weight rank-2 C (sigma1 = sigma2; avoids collapse to rank one),
ratio T1_3 / P_{>=1} and STAR ratio (P2 - 3P3)/P3; GHZ comparison."""
import numpy as np, itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import minimize
rng = np.random.default_rng(77)
def ptrace_keep(C, d, n, keep):
    R = C.reshape((d,)*(2*n)); letters = 'abcdefghijkl'; up = list(letters[:n]); lo = list(letters[n:2*n])
    for i in range(n):
        if i not in keep: lo[i] = up[i]
    out = ''.join(up[i] for i in keep) + ''.join(lo[i] for i in keep)
    R = np.einsum(''.join(up)+''.join(lo)+'->'+out, R); k = d**len(keep); return R.reshape(k, k)
def Pk(C, d, n=3):
    tr = {}
    for k in range(n+1):
        for R in itertools.combinations(range(n), k):
            CR = ptrace_keep(C, d, n, list(R)) if R else np.array([[np.trace(C)]]); tr[R] = np.trace(CR@CR).real
    P = np.zeros(n+1)
    for k in range(n+1):
        for T in itertools.combinations(range(n), k):
            P[k] += sum((-1)**len(set(R)&set(T))*v for R, v in tr.items())/2**n
    return P
def Cof(x, d):
    D = d**3; u = x[:D]+1j*x[D:2*D]; v = x[2*D:3*D]+1j*x[3*D:]
    Q, _ = np.linalg.qr(np.column_stack([u, v])); return (Q@Q.conj().T)/2
for d in [2, 3]:
    for which in ['T1ratio', 'star']:
        best = 9; bx = None
        for s in range(8 if d == 2 else 4):
            x0 = rng.normal(size=4*d**3)
            if s == 0: x0 = 0.05*x0; x0[0] += 1; x0[2*d**3 + d**3 - 1] += 1
            def f(x):
                P = Pk(Cof(x, d), d)
                if which == 'star': return P[2] - 3*P[3]
                return (40/9)*(P[2] - (7/3)*P[3])/P[1:].sum()
            r = minimize(f, x0, method='L-BFGS-B', options=dict(maxiter=300))
            if r.fun < best: best, bx = r.fun, r.x
        P = Pk(Cof(bx, d), d)
        print("d=%d %s: min = %.4e   (P1,P2,P3 at min = %s)" % (d, which, best, np.round(P[1:], 5)))
G = np.zeros((8, 8)); G[0,0] = G[7,7] = 0.5; P = Pk(G+0j, 2)
print("GHZ plane (|000>,|111>) equal weights: P =", np.round(P, 6), " T1/P>=1 =", (40/9)*(P[2]-(7/3)*P[3])/P[1:].sum(), " P2-3P3 =", P[2]-3*P[3])
