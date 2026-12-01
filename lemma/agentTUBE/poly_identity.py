"""Task 2 check: the EXACT identity in the polynomial rank-2 chart
   C(t) = U(t)V(t)^dag, U = [I; tE], V^dag = [I/sqrt2 + tA, tB]
   F(t) := q(C) - mu ||C||^2 = t^2 Q2 + t^3 Q3 + t^4 Q4, with
   L1 = [[A, B],[E/sqrt2, 0]], L2 = [[0,0],[EA, EB]], K = W^{(x)n} - mu, G = K C0:
   Q2 = <L1,K L1> + 2Re<G, EB>,  Q3 = 2Re<L1, K L2>,  Q4 = <L2, K L2>.
Also the brief's Schur chart is the same operator with E = D (I/sqrt2 + tA)^{-1}."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tube_core import *

rng = np.random.default_rng(1)
for n in (2, 3, 4):
    D = 3 ** n; m = mu(n)
    S = S_indices(n); Pp = perp_indices(n)
    cg = lambda *sh: rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
    A, B, E = cg(2, 2), cg(2, D - 2), cg(D - 2, 2)
    L1 = np.zeros((D, D), complex); L1[np.ix_(S, S)] = A; L1[np.ix_(S, Pp)] = B; L1[np.ix_(Pp, S)] = E / np.sqrt(2)
    L2 = np.zeros((D, D), complex); L2[np.ix_(Pp, S)] = E @ A; L2[np.ix_(Pp, Pp)] = E @ B
    K = lambda X: apply_W(X, n) - m * X
    G = G_diag(n)
    Q2 = np.real(np.vdot(L1, K(L1))) + 2 * np.real(np.vdot(G, L2))
    Q3 = 2 * np.real(np.vdot(L1, K(L2)))
    Q4 = np.real(np.vdot(L2, K(L2)))
    errs = []
    for t in (0.37, 1.3, -0.8):
        C = chart_poly(A, B, E, n, t)
        F = q(C, n) - m * np.real(np.vdot(C, C))
        errs.append(abs(F - (t**2 * Q2 + t**3 * Q3 + t**4 * Q4)) / max(1, abs(F)))
        # Schur chart equivalence
        Dm = E @ (np.eye(2) / np.sqrt(2) + t * A)
        C2 = chart_schur(A, B, Dm, n, t)
        errs.append(np.abs(C - C2).max())
    print(f"n={n}: max rel error of exact quartic identity / chart equivalence = {max(errs):.2e}")
