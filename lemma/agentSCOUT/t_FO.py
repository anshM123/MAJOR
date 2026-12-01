"""(FO_n)  sum_j ||Tr_j C||^2 <= n ||C||^2 + (1/2)|Tr C|^2   for rank(C) <= 2.
n=1: trace Cauchy-Schwarz; n=2: exactly the two-copy endpoint q_{2,1/2} >= 0 (BGH).  Test n=3,4,5:
families + adversarial L-BFGS on slack/||C||^2 (also rank 3 to see that rank matters)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from scipy.optimize import minimize
from scout import *
from fams import families
from rigidity import embed
def slack(C, n):
    N2 = np.vdot(C, C).real; tr = np.trace(C)
    s1 = sum(np.vdot(ptrace(C, n, [j]), ptrace(C, n, [j])).real for j in range(n))
    return (n*N2 + 0.5*abs(tr)**2 - s1)/N2
def obj(x, n, k):
    D = 3**n; z = x.reshape(4, D, k); U = z[0]+1j*z[1]; V = z[2]+1j*z[3]; C = U@V.conj().T
    N2 = np.vdot(C, C).real; tr = np.trace(C)
    f = n*N2 + 0.5*abs(tr)**2; G = n*C + 0.5*tr*np.eye(D)
    for j in range(n):
        T = ptrace(C, n, [j]); f -= np.vdot(T, T).real; G -= embed(T, n, [j])
    val = f/N2; Gn = (G - val*C)/N2
    gU = 2*(Gn@V); gV = 2*(Gn.conj().T@U)
    return val, np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
rng = np.random.default_rng(4)
for n in (3, 4, 5):
    fam = families(n) if n <= 4 else {}
    if fam:
        worst = min((slack(C, n), nm) for nm, C in fam.items())
        print(f"n={n} families: min slack = {worst[0]:+.6f} at {worst[1]}", flush=True)
    for k in (2, 3):
        best = np.inf; starts = []
        for C in list(fam.values())[:12]:
            if k == 2:
                X, Y = balanced(C); starts.append(np.concatenate([X.real.ravel(), X.imag.ravel(), Y.real.ravel(), Y.imag.ravel()]))
        starts += [rng.standard_normal(4*3**n*k) for _ in range(6 if n < 5 else 3)]
        for x0 in starts:
            r = minimize(obj, x0+1e-3*rng.standard_normal(x0.size), args=(n, k), jac=True, method='L-BFGS-B', options=dict(maxiter=3000))
            best = min(best, r.fun)
        print(f"n={n} rank<={k}: adversarial min slack/||C||^2 = {best:+.6f}", flush=True)
