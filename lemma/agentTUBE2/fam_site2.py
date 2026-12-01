import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""Product-spectator family entangled across site 1 | spectators (exact for any m = n-1).

Polynomial rank-2 chart  C(t) = U V^dag,
  u_c   = |c>|0..0> + t h_c |2> (x) psi_c^{(x)m}
  v_c^+ = <c|<0..0|/sqrt2 + t sum_c' A_cc' <c'|<0..0| + t g_c <2| (x) <phi_c|^{(x)m},
with phi_c(0) = psi_c(0) = 1 (vacuum component 1), c in {0,1}.
L1 normal to the cone tangent iff Tr A = 0 and g_c = -conj(h_c)/sqrt2.
F(t) = t^2 Q2 + t^3 Q3 + t^4 Q4 exactly.
"""
import numpy as np
from prodalg import Op, form, outer, ket, mu, s, r

e = np.eye(3)
vac = outer(e[0], e[0])


def build(par, m):
    A, g, h, phi, psi = par['A'], par['g'], par['h'], par['phi'], par['psi']
    C0 = Op([(1 / np.sqrt(2), outer(e[c], e[c]), vac) for c in (0, 1)])
    L1 = []
    for c in (0, 1):
        for c2 in (0, 1):
            L1.append((A[c, c2], outer(e[c], e[c2]), vac))
        L1.append((g[c], outer(e[c], e[2]), outer(e[0], phi[c])))
        L1.append((h[c] / np.sqrt(2), outer(e[2], e[c]), outer(psi[c], e[0])))
    L2 = []
    for c in (0, 1):
        for c2 in (0, 1):
            L2.append((h[c] * A[c, c2], outer(e[2], e[c2]), outer(psi[c], e[0])))
        L2.append((h[c] * g[c], outer(e[2], e[2]), outer(psi[c], phi[c])))
    return C0, Op(L1), Op(L2)


def norms(par, m):
    A, g, h, phi, psi = par['A'], par['g'], par['h'], par['phi'], par['psi']
    wv = lambda v: abs(v[0]) ** 2 + (5 / 3) * (abs(v[1]) ** 2 + abs(v[2]) ** 2)
    fv = lambda v: np.vdot(v, v).real
    nw = np.sum(abs(A) ** 2) + sum(abs(g[c]) ** 2 * wv(phi[c]) ** m + abs(h[c]) ** 2 / 2 * wv(psi[c]) ** m for c in (0, 1))
    nf = np.sum(abs(A) ** 2) + sum(abs(g[c]) ** 2 * fv(phi[c]) ** m + abs(h[c]) ** 2 / 2 * fv(psi[c]) ** m for c in (0, 1))
    return nw, nf


def Qs(par, m):
    n = m + 1
    ls = np.log(mu(n))
    C0, L1, L2 = build(par, m)
    K = lambda P, Q: form(P, Q, m, True, ls) - form(P, Q, m, False, 0.0)  # (W - mu)/mu
    Q2 = (K(L1, L1) + 2 * K(C0, L2)).real
    Q3 = (2 * K(L1, L2)).real
    Q4 = K(L2, L2).real
    return Q2, Q3, Q4   # all in units of mu


def unpack(x, m):
    # x real vector: A (traceless, 2 complex dof... use 3 complex), h (2 complex), phi[1:],psi[1:] (2x2 complex each)
    z = x[0::2] + 1j * x[1::2]
    A = np.array([[z[0], z[1]], [z[2], -z[0]]])
    h = z[3:5]
    g = -np.conj(h) / np.sqrt(2)
    phi = [ket(1, z[5], z[6]), ket(1, z[7], z[8])]
    psi = [ket(1, z[9], z[10]), ket(1, z[11], z[12])]
    return dict(A=A, g=g, h=h, phi=phi, psi=psi)


NX = 26
