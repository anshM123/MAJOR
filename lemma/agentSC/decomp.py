# For slice rank-2 C: test sufficient condition  min_{C=C1+C2 rank-1} T(C1)+T(C2) <= ||C||^2
import sys, numpy as np
from scipy.optimize import minimize
from sclib import sectors, unpack, obj, stats
n, d, trials = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
D = d**n
def Tval(C):
    comps = sectors(C, n, d, 2)
    return d*np.vdot(comps[1], comps[1]).real   # = sum_i ||Tr_i C||^2 when on slice-ish; T in general = d<C,sum E_i C>
def Tfull(C):
    T = C.reshape([d]*(2*n)); s = 0
    for i in range(n):
        t = np.trace(T, axis1=i, axis2=i+n); s += np.vdot(t, t).real
    return s
rng = np.random.default_rng(5)
for t in range(trials):
    # random slice point: maximise  w*P1 - 1000 P>=2 with random w in [0,1] to get varied points
    w = rng.uniform(0.0, 1.0)
    z0 = rng.standard_normal(4*D*2)
    def o2(z):
        f, g = obj(z, n, d, 2, 1000.0/ max(w,1e-3))
        return w*f/ max(w,1e-3), w*g/max(w,1e-3)
    res = minimize(lambda z: obj(z, n, d, 2, 0.0) if False else obj(z,n,d,2,200.0), z0, jac=True, method='L-BFGS-B', options={'maxiter':200})
    # stop early -> generic-ish slice point; then polish constraint only
    def pen(z):
        X, Y = unpack(z, n, d, 2); C = X@Y.conj().T
        comps = sectors(C, n, d, 2); N = np.vdot(C,C).real
        F = np.vdot(C, comps[2]).real; f = F/N
        W = (comps[2]-f*C)/N; gX = W@Y; gY = W.conj().T@X
        return f, np.concatenate([2*gX.real.ravel(),2*gX.imag.ravel(),2*gY.real.ravel(),2*gY.imag.ravel()])
    res = minimize(pen, res.x, jac=True, method='L-BFGS-B', options={'maxiter':5000,'gtol':1e-14,'ftol':1e-16})
    X, Y = unpack(res.x, n, d, 2); C = X@Y.conj().T; N = np.vdot(C,C).real
    st = stats(C, n, d)
    # decompositions: X G, Y G^{-dag}
    def dec(gz):
        G = (gz[:4]+1j*gz[4:]).reshape(2,2)
        if abs(np.linalg.det(G))<1e-8: return 1e3
        XG = X@G; YG = Y@np.linalg.inv(G).conj().T
        return sum(Tfull(np.outer(XG[:,a], YG[:,a].conj())) for a in range(2))/N
    best = min(minimize(dec, rng.standard_normal(8), method='Nelder-Mead', options={'maxiter':4000,'xatol':1e-10,'fatol':1e-12}).fun for _ in range(6))
    U,s,Vh = np.linalg.svd(C); svd = sum(Tfull(s[a]*np.outer(U[:,a],Vh[a].conj())) for a in range(2))/N
    print(f"trial {t}: P>=2={st[2] if len(st)>2 else 0:.1e} P1={st[1]:.5f} T/N={Tfull(C)/N:.5f}  min_dec sumT/N={best:.5f}  svd sumT/N={svd:.5f}", flush=True)
