"""agentO1B: homogeneous helper functions (numpy, complex, any d), independent of o1lib's unit-norm assumption.

For vectors (not necessarily unit) on m sites of dim d (arrays shape (d,)*m):
  xR(A,B)[R]   = Tr rho^A_R rho^B_R     (rho^A_R = Tr_{R^c}|A><A|, unnormalised)
  law(A,B)[E]  = <AB|Pi_E|AB> = 2^-m sum_R (-1)^{|R&E|} xR[R]          (sums to |A|^2|B|^2)
  En(A,B)      = <AB|G-1|AB>  = sum_R c_R xR[R] - |A|^2|B|^2           (>= 0)
  Zf(p0,p1,c0,c1) = <p0 c1|G|p1 c0> = sum_R c_R Tr(X_R Y_R^dag)
  Bp(piU, piV, t) = sum_E beta^|E| sqrt(piU_E piV_E),  B(piU,piV,t) with w_E
"""
import numpy as np
import o1lib as L


def mats(v, m, d):
    return L.mats(np.asarray(v, complex).reshape((d,) * m), m, d)


def xR(A, B, m, d):
    return L.xR(mats(A, m, d), mats(B, m, d))


def law(A, B, m, d):
    if m == 0:
        return np.array([abs(np.vdot(A, A) * np.vdot(B, B))])
    return np.real(L.walsh(xR(A, B, m, d), m))


def cR(m, t):
    return L.weights(m, t)[1]


def En(A, B, m, d, t):
    if m == 0:
        return 0.0
    return float(np.real(np.sum(cR(m, t) * xR(A, B, m, d))) - np.vdot(A, A).real * np.vdot(B, B).real)


def Zf(p0, p1, c0, c1, m, d, t):
    if m == 0:
        return complex(np.conj(p0.reshape(-1)[0]) * p1.reshape(-1)[0] * np.conj(c1.reshape(-1)[0]) * c0.reshape(-1)[0])
    M = [mats(v, m, d) for v in (p0, p1, c0, c1)]
    cr = L.crossR(M[0], M[1], M[2], M[3])
    return complex(np.sum(cR(m, t) * cr))


def beta(t):
    return max(2 * t - 1, 0.0)


def Bp(piU, piV, m, t):
    pc = L.popcount(m) if m > 0 else np.array([0])
    b = beta(t)
    w = np.array([b ** k if k > 0 else 1.0 for k in pc])
    return float(np.sum(w * np.sqrt(np.clip(piU, 0, None) * np.clip(piV, 0, None))))


def Bt(piU, piV, m, t):
    pc = L.popcount(m) if m > 0 else np.array([0])
    w = np.array([t ** k if k % 2 == 0 else t ** (k - 1) for k in pc])
    return float(np.sum(w * np.sqrt(np.clip(piU, 0, None) * np.clip(piV, 0, None))))


def Mop(p0, p1, m, d, t):
    """M = Tr_1[(|p1><p0| (x) 1) G], so that Z = <c1|M|c0>.  Built column by column via Zf."""
    D = d ** m
    out = np.zeros((D, D), complex)
    for i in range(D):
        for j in range(D):
            ei = np.zeros(D, complex); ei[i] = 1; ej = np.zeros(D, complex); ej[j] = 1
            out[i, j] = Zf(p0, p1, ej.reshape((d,) * m), ei.reshape((d,) * m), m, d, t)
    return out


def kron_list(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out


def rand_unit(n, rng, real=False):
    v = rng.standard_normal(n) + (0 if real else 1j * rng.standard_normal(n))
    return v / np.linalg.norm(v)


def rand_onb_pair(d, rng):
    """two orthonormal vectors in C^d"""
    Q, _ = np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
    return Q[:, 0], Q[:, 1]
