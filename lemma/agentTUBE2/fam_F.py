"""Lemma-F (factorised) sign-flip family in the polynomial chart, exact for any m:
   C(t) = (P/sqrt2) (x) (|0..0> + t psit)(<0..0| + t phit^dag),
   psit = psi^{(x)m} - |0..0>,  phit = phi^{(x)m} - |0..0>,  psi = (1, e1, e2), phi = (1, -e1, -e2)
(phi(a) = -psi(a) is exactly the normality condition).  Then
   L1 = (P/sqrt2)(x)(|0><phit| + |psit><0|),  L2 = (P/sqrt2)(x)|psit><phit|   (A = 0, E = sqrt2*..., B=...)
and F(t) = t^2 Q2 + t^3 Q3 + t^4 Q4.  We report kappa3 = |Q3|/(Q2 |theta|_F) and |Q3|/(mu|theta|_w^2|theta|_F).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from prodalg import Op, form, outer, ket, mu

e = np.eye(3); vac = outer(e[0], e[0]); P = np.diag([1, 1, 0]).astype(complex) / np.sqrt(2)


def ops(e1, e2):
    psi = ket(1, e1, e2); phi = ket(1, -e1, -e2); z = e[0]
    C0 = Op([(1, P, vac)])
    # |0><phit| = |0><phi|^m - |0><0|^m
    L1 = Op([(1, P, outer(z, phi)), (-1, P, vac), (1, P, outer(psi, z)), (-1, P, vac)])
    L2 = Op([(1, P, outer(psi, phi)), (-1, P, outer(psi, z)), (-1, P, outer(z, phi)), (1, P, vac)])
    return C0, L1, L2, psi, phi


def Qs(e1, e2, m):
    n = m + 1; ls = np.log(mu(n))
    C0, L1, L2, psi, phi = ops(e1, e2)
    K = lambda A, B: form(A, B, m, True, ls) - form(A, B, m, False, 0.0)
    Q2 = (K(L1, L1) + 2 * K(C0, L2)).real
    Q3 = (2 * K(L1, L2)).real
    Q4 = K(L2, L2).real
    # norms of theta: B = row part, E = col part; |B|^2 = sum_{y != 0} |phi^m(y)|^2 /2 *2 (two c's)
    f = lambda v: (np.vdot(v, v).real) ** m - 1
    w = lambda v: (abs(v[0]) ** 2 + 5 / 3 * (abs(v[1]) ** 2 + abs(v[2]) ** 2)) ** m - 1
    # L1 has B = (1/sqrt2) per c (2 c's): |B|^2 = f(phi); E/sqrt2 block = (1/sqrt2) psit per c: |E|^2/2 = f(psi)
    nF = f(phi) + f(psi)
    nW = w(phi) + w(psi)
    return Q2, Q3, Q4, nF, nW

if __name__ == "__main__":
    for m in (1, 2, 3, 5, 10, 20, 50, 100, 200):
        best = (0, None); bestw = (0, None)
        for eps in np.concatenate([np.linspace(0.01, 1.5, 150)]):
            Q2, Q3, Q4, nF, nW = Qs(eps, 0, m)
            k = abs(Q3) / (Q2 * np.sqrt(nF)); kw = abs(Q3) / (nW * np.sqrt(nF))
            if k > best[0]: best = (k, eps, Q2, Q3, Q4, nF)
            if kw > bestw[0]: bestw = (kw, eps)
        k, eps, Q2, Q3, Q4, nF = best
        print(f"m={m:4d}: max_eps |Q3|/(Q2|th|_F) = {k:9.4f} at eps={eps:.3f} (Q3^2/(4Q2Q4)={Q3**2/(4*Q2*Q4):.4f}, |th|_F={np.sqrt(nF):.3g});  max |Q3|/(mu|th|_w^2|th|_F) = {bestw[0]:.4f} at eps={bestw[1]:.3f}")
