"""Dense polynomials in 7 commuting variables, homogeneous of fixed degree (monomial = count vector n)."""
import itertools
import numpy as np
from math import factorial

NV = 7


class Mono:
    def __init__(self, N, nv=7):
        global NV
        self.nv = nv
        NV_ = nv
        self.N = N
        self.B = N + 1
        self.mons = {}
        self.codes = {}
        self.index = {}
        for d in range(N + 1):
            L = []
            for comb in itertools.combinations_with_replacement(range(NV_), d):
                n = [0] * NV_
                for t in comb:
                    n[t] += 1
                L.append(tuple(n))
            L.sort()
            arr = np.array(L, dtype=np.int64).reshape(-1, NV_)
            self.mons[d] = arr
            code = (arr * (self.B ** np.arange(NV_))).sum(1)
            order = np.argsort(code)
            self.codes[d] = (code[order], order)
            self.index[d] = {tuple(m): i for i, m in enumerate(L)}
        self._tab = {}

    def size(self, d):
        return len(self.mons[d])

    def code(self, d):
        return (self.mons[d] * (self.B ** np.arange(self.nv))).sum(1)

    def table(self, d1, d2):
        key = (d1, d2)
        if key not in self._tab:
            c1 = self.code(d1); c2 = self.code(d2)
            s = c1[:, None] + c2[None, :]
            sc, order = self.codes[d1 + d2]
            pos = np.searchsorted(sc, s)
            self._tab[key] = order[pos].astype(np.int64)
        return self._tab[key]

    def mul(self, P1, d1, P2, d2):
        T = self.table(d1, d2)
        M = self.size(d1 + d2)
        prod = np.outer(P1, P2).ravel()
        Tr = T.ravel()
        out = np.bincount(Tr, weights=prod.real, minlength=M) + 1j * np.bincount(Tr, weights=prod.imag, minlength=M)
        return out

    def linear(self, coeffs):
        """linear form sum_t coeffs[t] z_t as degree-1 vector."""
        v = np.zeros(self.size(1), complex)
        for t in range(self.nv):
            n = [0] * self.nv; n[t] = 1
            v[self.index[1][tuple(n)]] = coeffs[t]
        return v

    def one(self):
        return np.ones(1, complex)

    def power(self, L, k):
        P = self.one(); d = 0
        for _ in range(k):
            P = self.mul(P, d, L, 1); d += 1
        return P


def multinom(n):
    r = factorial(sum(n))
    for x in n:
        r //= factorial(x)
    return r
