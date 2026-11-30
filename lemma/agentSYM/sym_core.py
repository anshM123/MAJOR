"""agentSYM core: the endpoint form q_{n,s}(C) = sum_J (-s)^{|J|} ||Tr_J C||_F^2 on bosonic operators
C in End(Sym^n C^d) (range and co-range in the symmetric subspace), d = 2 or 3.

Bases.
  normalised occupation basis |alpha>, alpha in N^d, |alpha| = n;
  unnormalised Dicke basis  d_alpha = sum_{words of type alpha} |w>,  <d_alpha|d_alpha> = mult(alpha) = n!/alpha!.
  d_alpha = sum_i |i> (x) d_{alpha - e_i}  (first site split off)  =>  Tr_1 |d_a><d_b| = sum_i |d_{a-e_i}><d_{b-e_i}|.
Hence for C = sum c_ab |d_a><d_b| with integer c, every Tr_[k] C has integer coefficients (exact arithmetic), and
  ||Tr_[k] C||^2 = sum_ab |c^(k)_ab|^2 mult(a) mult(b),  q = sum_k binom(n,k) (-s)^k ||Tr_[k] C||^2   (S_n symmetry).

Float route (normalised basis): Tr_[k] C = ((n-k)!/n!) A^k C with A(C) = sum_i a_i C a_i^dag, a_i the bosonic
annihilators a_i|alpha> = sqrt(alpha_i)|alpha - e_i>.
"""
import numpy as np
import scipy.sparse as sp
from math import comb, factorial, lgamma, exp
from fractions import Fraction


def basis(n, d=3):
    if d == 2:
        return [(a, n - a) for a in range(n + 1)]
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)]


def mult(al):
    r = factorial(sum(al))
    for x in al:
        r //= factorial(x)
    return r


_ANN = {}


def ann(m, d=3):
    """normalised annihilators a_i : Sym^m -> Sym^{m-1} (sparse, real)"""
    key = (m, d)
    if key not in _ANN:
        B, Bm = basis(m, d), basis(m - 1, d)
        idx = {t: k for k, t in enumerate(Bm)}
        out = []
        for i in range(d):
            r, c, v = [], [], []
            for k, t in enumerate(B):
                if t[i] > 0:
                    tt = list(t); tt[i] -= 1
                    r.append(idx[tuple(tt)]); c.append(k); v.append(np.sqrt(t[i]))
            A = sp.csr_matrix((v, (r, c)), shape=(len(Bm), len(B)))
            out.append((A, A.T.tocsr()))
        _ANN[key] = out
    return _ANN[key]


def A_op(X, m, d=3):
    return sum(a @ (a @ X.T).T for a, aT in ann(m, d))


def A_adj(X, m, d=3):
    return sum(aT @ (aT @ X.T).T for a, aT in ann(m, d))


def coef(n, j, s):
    # binom(n,j) (-s)^j ((n-j)!/n!)^2 = (-s)^j (n-j)!/(j! n!)
    return (-s) ** j * exp(lgamma(n - j + 1) - lgamma(j + 1) - lgamma(n + 1))


def q_grad(C, n, s, d=3):
    """float q and Wirtinger gradient dq/d conj(C) (normalised basis)"""
    Xs = [C]
    for j in range(1, n + 1):
        Xs.append(A_op(Xs[-1], n - j + 1, d))
    cs = [coef(n, j, s) for j in range(n + 1)]
    q = sum(cs[j] * np.vdot(X, X).real for j, X in enumerate(Xs))
    G = cs[n] * Xs[n]
    for j in range(n, 0, -1):
        G = cs[j - 1] * Xs[j - 1] + A_adj(G, n - j + 1, d)
    return q, G


def F_float(C, n, d=3):
    """F_k = ||Tr_[k] C||^2, k = 0..n (float, normalised basis)"""
    out = []; X = C
    for k in range(n + 1):
        out.append(np.vdot(X, X).real * exp(2 * (lgamma(n - k + 1) - lgamma(n + 1))))
        if k < n:
            X = A_op(X, n - k, d)
    return out


def q_from_F(F, n, s):
    """q = sum_k binom(n,k)(-s)^k F_k with exact rational weights; F may be Fractions/ints or floats"""
    s = Fraction(s)
    return sum(comb(n, k) * (-s) ** k * Fraction(F[k]) for k in range(n + 1))


# ---------------- exact integer route (unnormalised Dicke basis) ----------------
def _tr1_int(c, n, d, Bn, Bm_idx):
    """one-site partial trace on integer coefficient matrix c (object array) over basis(n) -> basis(n-1)"""
    Bm = basis(n - 1, d)
    Dm = len(Bm)
    out = np.zeros((Dm, Dm), dtype=object)
    idxn = {t: k for k, t in enumerate(Bn)}
    for i in range(d):
        # rows/cols of Bm shifted by +e_i inside Bn
        sel = []
        for t in Bm:
            tt = list(t); tt[i] += 1
            sel.append(idxn[tuple(tt)])
        sel = np.array(sel)
        out = out + c[np.ix_(sel, sel)]
    return out


def F_exact(c, n, d=3):
    """c: object array of exact (int/Fraction) coefficients in the unnormalised Dicke basis of Sym^n.
    returns [||Tr_[k] C||^2 for k = 0..n] exactly."""
    F = []
    cur = c
    for k in range(n + 1):
        m = n - k
        Bm = basis(m, d)
        w = np.array([mult(t) for t in Bm], dtype=object)
        W = np.outer(w, w)
        val = (cur * np.conj(cur) * W).sum() if cur.dtype == object else None
        F.append(val)
        if k < n:
            cur = _tr1_int(cur, m, d, Bm, None)
    return F


def q_exact_real_imag(cre, cim, n, s, d=3):
    """exact q for C = (cre + i cim) in the unnormalised basis, cre/cim integer object arrays.
    Tr is real-linear with real coefficients => ||Tr C||^2 = ||Tr Re||^2 + ||Tr Im||^2."""
    F1 = F_exact_real(cre, n, d)
    F2 = F_exact_real(cim, n, d) if cim is not None else [0] * (n + 1)
    F = [a + b for a, b in zip(F1, F2)]
    return q_from_F(F, n, s), F


def F_exact_real(c, n, d=3):
    F = []
    cur = c
    for k in range(n + 1):
        m = n - k
        Bm = basis(m, d)
        w = np.array([mult(t) for t in Bm], dtype=object)
        F.append(int(((cur * cur) * np.outer(w, w)).sum()))
        if k < n:
            cur = _tr1_int(cur, m, d, Bm, None)
    return F


def norm2_exact(cre, cim, n, d=3):
    w = np.array([mult(t) for t in basis(n, d)], dtype=object)
    W = np.outer(w, w)
    r = int(((cre * cre) * W).sum())
    if cim is not None:
        r += int(((cim * cim) * W).sum())
    return r


def to_unnormalised_int(C, n, d=3, bits=40):
    """round C (normalised basis, complex) to integer coefficients in the unnormalised basis, scale 2^bits.
    returns (cre, cim) object arrays."""
    w = np.array([mult(t) for t in basis(n, d)], dtype=float)
    sq = np.sqrt(w)
    cu = C / np.outer(sq, sq)           # coefficient in front of |d_a><d_b|
    # scale so that the largest |cu| ~ 2^bits
    mx = np.abs(cu).max()
    e = bits - int(np.ceil(np.log2(mx)))
    sc = 2.0 ** e
    cre = np.vectorize(lambda x: int(round(x)), otypes=[object])(cu.real * sc)
    cim = np.vectorize(lambda x: int(round(x)), otypes=[object])(cu.imag * sc)
    if all(v == 0 for v in cim.ravel()):
        cim = None
    return cre, cim


def gamma(n, k, s, d=3):
    """eigenvalue of q on the irreducible component of End(Sym^n C^d) of 'degree' k (V_(k,k) for d=3, spin k for
    d=2): sum_j (-s)^j C(n-k,j) C(n+k+d-1,j)/C(n,j)   (bosonic-sector-notes Sec. 1(b) for d = 3)."""
    s = Fraction(s)
    return sum((-s) ** j * comb(n - k, j) * comb(n + k + d - 1, j) / Fraction(comb(n, j)) for j in range(n - k + 1))


# ---------------- extended-precision float route (numpy longdouble, 64-bit mantissa) ----------------
_ANNLD = {}


def ann_ld(m, d=3):
    key = (m, d)
    if key not in _ANNLD:
        B, Bm = basis(m, d), basis(m - 1, d)
        idx = {t: k for k, t in enumerate(Bm)}
        out = []
        for i in range(d):
            r, c, v = [], [], []
            for k, t in enumerate(B):
                if t[i] > 0:
                    tt = list(t); tt[i] -= 1
                    r.append(idx[tuple(tt)]); c.append(k); v.append(np.sqrt(np.longdouble(t[i])))
            A = sp.csr_matrix((np.array(v, dtype=np.longdouble), (r, c)), shape=(len(Bm), len(B)))
            out.append((A, A.T.tocsr()))
        _ANNLD[key] = out
    return _ANNLD[key]


def q_grad_ld(C, n, s, d=3):
    """q and dq/d conj(C) in long double. T_j = Tr_[j] C = A(T_{j-1})/(n-j+1); q = sum_j binom(n,j)(-s)^j ||T_j||^2.
    s must be a Fraction (exact coefficients rounded once to long double)."""
    s = Fraction(s)
    cs = []
    for j in range(n + 1):
        c = comb(n, j) * (-s) ** j
        cs.append(np.longdouble(c.numerator) / np.longdouble(c.denominator) if abs(c.numerator) < 2 ** 62 else
                  np.longdouble(str(c.numerator)) / np.longdouble(str(c.denominator)))
    C = C.astype(np.clongdouble)
    Ts = [C]
    for j in range(1, n + 1):
        m = n - j + 1
        Ts.append(sum(a @ (a @ Ts[-1].T).T for a, aT in ann_ld(m, d)) / np.longdouble(m))
    q = sum(cs[j] * (Ts[j].real ** 2 + Ts[j].imag ** 2).sum() for j in range(n + 1))
    G = cs[n] * Ts[n]
    for j in range(n, 0, -1):
        m = n - j + 1
        G = cs[j - 1] * Ts[j - 1] + sum(aT @ (aT @ G.T).T for a, aT in ann_ld(m, d)) / np.longdouble(m)
    return q, G
