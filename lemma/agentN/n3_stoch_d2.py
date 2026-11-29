"""d=2: test stochastic dominance N <=_st 1+Bin(k-1,1/2), N = number of sites of psi_C=vec(C) in the local
Bell vector Omega (site i of H with site i of Hbar).  P(N>=m) = <psi|Q_m|psi>, maximise over rank-2 C."""
import numpy as np, sys
from scipy.optimize import minimize
from math import comb
k = int(sys.argv[1]); starts = int(sys.argv[2]); d = 2; m_ = d**k
om = np.eye(2).reshape(4)/np.sqrt(2); PO = np.outer(om, om); PP = np.eye(4) - PO
def apply_sector_weights(psi, lam):
    """returns sum_T lam[|T|] ||Pi_T psi||^2 by enumerating T via local projector application."""
    T = psi.reshape((2,)*k + (2,)*k)
    # interleave to (4,)*k
    T = np.transpose(T, [a for i in range(k) for a in (i, k+i)]).reshape((4,)*k)
    # dynamic: dictionary count-> tensor
    comps = {0: T}
    for i in range(k):
        new = {}
        for n, X in comps.items():
            A = np.tensordot(PO, X, axes=([1], [i])); A = np.moveaxis(A, 0, i)
            B = np.tensordot(PP, X, axes=([1], [i])); B = np.moveaxis(B, 0, i)
            new[n+1] = new.get(n+1, 0) + A; new[n] = new.get(n, 0) + B
        comps = new
    return sum(lam[n]*np.sum(np.abs(X)**2) for n, X in comps.items())
def law(psi):
    return [apply_sector_weights(psi, [1.0 if j == n else 0.0 for j in range(k+1)]) for n in range(k+1)]
def unpack(p):
    U = (p[:2*m_]+1j*p[2*m_:4*m_]).reshape(m_, 2); V = (p[4*m_:6*m_]+1j*p[6*m_:]).reshape(m_, 2)
    C = U @ V.conj().T; psi = C.reshape(-1); return psi/np.linalg.norm(psi)
rng = np.random.default_rng(k)
for m in range(1, k+1):
    target = sum(comb(k-1, n-1) for n in range(m, k+1))/2**(k-1)
    lam = [1.0 if n >= m else 0.0 for n in range(k+1)]
    best = 0
    for s in range(starts):
        r = minimize(lambda p: -apply_sector_weights(unpack(p), lam), rng.standard_normal(8*m_), method='L-BFGS-B',
                     options={'maxiter': 2000})
        best = max(best, -r.fun)
    print(f"k={k} m={m}: max P(N>=m) = {best:.6f}   1+Bin bound = {target:.6f}   {'OK' if best <= target+1e-7 else 'VIOLATED'}")
