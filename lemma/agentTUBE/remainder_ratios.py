"""Task 2 (numerical part): size of the exact cubic and quartic remainders relative to the
quadratic part, in the Frobenius norm and in the excitation-weighted norm.

Polynomial chart (exact):  F(t) = t^2 Q2 + t^3 Q3 + t^4 Q4  (see poly_identity.py).
theta = (A, B, E) restricted to first-order data whose L1 = [[A,B],[E/sqrt2,0]] is NORMAL to the
equality cone.  Norms:
   ||theta||_F^2 = ||L1||^2 = ||A||^2 + ||B||^2 + ||E||^2/2
   ||theta||_w^2 = ||A||^2 + sum_y a_{k(y)} (|B[:,y]|^2 + |E[y,:]|^2/2),   a_k = (5/3)^k,
k(y) = number of excited spectators (sites 2..n) of the basis state y.
We maximise (over normal theta)
   kap3_X = -Q3 / (Q2 ||theta||_X),   kap4_X = -Q4 / (Q2 ||theta||_X^2),   X in {F, w}.
A uniform-in-n bound kap3_F, kap4_F <= K would give a Frobenius tube of radius ~1/K by itself.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from tube_core import *
from hessian_check import real_basis, tangent_real, hessian


def setup(n):
    H, Ms, basis = hessian(n)
    Tq = tangent_real(n, Ms)
    N = H.shape[0]
    Pn = np.eye(N) - Tq @ Tq.T
    w, V = np.linalg.eigh(Pn)
    Nb = V[:, w > 0.5]
    D = 3 ** n
    S = S_indices(n); Pp = perp_indices(n)
    kexc = np.array([sum(1 for x in digits_of(y, n)[1:] if x != 0) for y in Pp])
    # weight per real coordinate
    wt = np.ones(N)
    pos = {y: i for i, y in enumerate(Pp)}
    for k, (a, b, typ, ph) in enumerate(basis):
        if typ == 'SP':
            wt[k] = (5 / 3) ** kexc[pos[b]]
        elif typ == 'PS':
            wt[k] = (5 / 3) ** kexc[pos[a]]
    return dict(n=n, H=H, Nb=Nb, basis=basis, S=S, Pp=Pp, wt=wt, D=D, G=G_diag(n), m=mu(n))


def qs(ctx, th):
    n, D, S, Pp = ctx['n'], ctx['D'], ctx['S'], ctx['Pp']
    L = np.zeros((D, D), complex)
    for k, (a, b, typ, ph) in enumerate(ctx['basis']):
        L[a, b] += th[k] * ph
    A = L[np.ix_(S, S)]; B = L[np.ix_(S, Pp)]; E = np.sqrt(2) * L[np.ix_(Pp, S)]
    L2 = np.zeros((D, D), complex)
    L2[np.ix_(Pp, S)] = E @ A; L2[np.ix_(Pp, Pp)] = E @ B
    m = ctx['m']
    K = lambda X: apply_W(X, n) - m * X
    Q2 = th @ ctx['H'] @ th
    KL2 = K(L2)
    Q3 = 2 * np.real(np.vdot(L, KL2))
    Q4 = np.real(np.vdot(L2, KL2))
    return Q2, Q3, Q4


def worst(ctx, which, norm, nstart=6, seed=0):
    rng = np.random.default_rng(seed)
    Nb = ctx['Nb']; wt = ctx['wt']

    def f(x):
        th = Nb @ x
        Q2, Q3, Q4 = qs(ctx, th)
        nf = np.sqrt(th @ th) if norm == 'F' else np.sqrt(th @ (wt * th))
        val = (-Q3 / (Q2 * nf)) if which == 3 else (-Q4 / (Q2 * nf ** 2))
        return -val
    best = -np.inf
    for st in range(nstart):
        x0 = rng.standard_normal(Nb.shape[1])
        if st % 2 == 1:  # bias to low excitation
            th = Nb @ x0
            th = th / np.sqrt(wt) ** 3
            x0 = Nb.T @ th
        r = minimize(f, x0, method='L-BFGS-B', options={'maxiter': int(os.environ.get('RR_IT', 300))})
        best = max(best, -r.fun)
    return best


if __name__ == "__main__":
    for n in [int(a) for a in sys.argv[1:]] or [2, 3]:
        ctx = setup(n)
        out = []
        for which in (3, 4):
            for norm in ('F', 'w'):
                out.append((which, norm, worst(ctx, which, norm, nstart=4)))
        print(f"n={n}: " + "; ".join(f"max kap{w}_{nm} = {v:.4f}" for w, nm, v in out), flush=True)
