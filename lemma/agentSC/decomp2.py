# Better test of: exists C = C1 + C2 rank-one with T(C1)+T(C2) <= ||C||^2  (slice C)
import sys, numpy as np
from scipy.optimize import minimize
from sclib import sectors, unpack, obj, stats
n, d, trials, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
D = d**n
def Tfull(C):
    T = C.reshape([d]*(2*n)); s = 0
    for i in range(n):
        t = np.trace(T, axis1=i, axis2=i+n); s += np.vdot(t, t).real
    return s
def pen(z):
    X, Y = unpack(z, n, d, 2); C = X@Y.conj().T
    comps = sectors(C, n, d, 2); N = np.vdot(C,C).real
    f = np.vdot(C, comps[2]).real/N
    W = (comps[2]-f*C)/N; gX = W@Y; gY = W.conj().T@X
    return f, np.concatenate([2*gX.real.ravel(),2*gX.imag.ravel(),2*gY.real.ravel(),2*gY.imag.ravel()])
rng = np.random.default_rng(11)
for t in range(trials):
    z0 = rng.standard_normal(4*D*2)
    if mode == 'max':
        z0 = minimize(obj, z0, args=(n,d,2,200.0), jac=True, method='L-BFGS-B', options={'maxiter':3000}).x
    res = minimize(pen, z0, jac=True, method='L-BFGS-B', options={'maxiter':20000,'gtol':1e-15,'ftol':1e-18})
    X, Y = unpack(res.x, n, d, 2); C = X@Y.conj().T; N = np.vdot(C,C).real
    def dec(gz):
        G = (gz[:4]+1j*gz[4:]).reshape(2,2)
        dt = abs(np.linalg.det(G))
        if dt < 1e-6: return 1e3
        XG = X@G; YG = Y@np.linalg.inv(G).conj().T
        return sum(Tfull(np.outer(XG[:,a], YG[:,a].conj())) for a in range(2))/N
    best = min(minimize(dec, rng.standard_normal(8), method='BFGS', options={'gtol':1e-10}).fun for _ in range(15))
    print(f"trial {t}: P>=2={res.fun:.1e} T/N={Tfull(C)/N:.5f}  min_dec sumT/N={best:.5f}", flush=True)
