"""Exact algebra for operators that are sums of terms  coef * M1 (x) X^{(x)m}
(site-1 operator M1, the SAME spectator operator X on all m = n-1 spectators).

  <X1 (x) Y^m, W^{(x)n} (X2 (x) Z^m)> = <X1, W X2> * <Y, W Z>^m,  <X, W Y> = Tr X^dag Y - s conj(Tr X) Tr Y.

Exact for every m (no truncation); cost O(#terms^2).  A log-scale avoids overflow.
"""
import numpy as np

s = 2.0 / 5.0
r = 3.0 / 5.0


def mu(n):
    return (1.0 / 3.0) * r ** n


class Op:
    """Sum of terms coef * M1 (x) X^{(x)m}."""

    def __init__(self, terms=None):
        self.terms = list(terms or [])

    def __add__(self, o):
        return Op(self.terms + o.terms)

    def scale(self, a):
        return Op([(a * c, M, X) for (c, M, X) in self.terms])

    def arrays(self):
        c = np.array([t[0] for t in self.terms], complex)
        M = np.array([t[1] for t in self.terms], complex)
        X = np.array([t[2] for t in self.terms], complex)
        return c, M, X


def _gram(M1, M2, W):
    g = np.einsum('aij,bij->ab', M1.conj(), M2)
    if W:
        t1 = np.einsum('aii->a', M1)
        t2 = np.einsum('bii->b', M2)
        g = g - s * np.outer(t1.conj(), t2)
    return g


def form(P, Q, m, W=True, logscale=0.0):
    """<P, W^{(x)n} Q> (W=True) or <P, Q> (W=False), times exp(-logscale)."""
    c1, M1, X1 = P.arrays()
    c2, M2, X2 = Q.arrays()
    a = _gram(M1, M2, W)
    b = _gram(X1, X2, W)
    with np.errstate(divide='ignore', invalid='ignore'):
        lb = np.where(b != 0, m * np.log(np.where(b != 0, b, 1)) - logscale, -np.inf)
    val = np.where(b != 0, np.exp(lb), 0)
    return np.sum(np.conj(c1)[:, None] * c2[None, :] * a * val)


def ket(*v):
    return np.array(v, complex)


def outer(a, b):
    return np.outer(a, np.conj(b))
