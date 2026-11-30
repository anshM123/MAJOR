"""Independent referee code (agentSYMCHK). Nothing imported from agentSYM."""
import itertools
from fractions import Fraction
from math import factorial, comb
import numpy as np

d = 3


def occupations(n):
    return [o for o in itertools.product(range(n + 1), repeat=d) if sum(o) == n]


def sym_isometry(n):
    """V: (3^n x D) with orthonormal columns spanning Sym^n(C^3), column = normalised symmetrised occupation state."""
    occs = occupations(n)
    idx = {o: i for i, o in enumerate(occs)}
    V = np.zeros((d ** n, len(occs)))
    for t, string in enumerate(itertools.product(range(d), repeat=n)):
        o = tuple(string.count(c) for c in range(d))
        V[t, idx[o]] = 1.0
    V /= np.linalg.norm(V, axis=0)
    return V, occs


def collective(n, V):
    """Restrictions to Sym^n of sum_sites E_ij."""
    D = V.shape[1]
    T = V.reshape((d,) * n + (D,))
    out = {}
    for i in range(d):
        for j in range(d):
            E = np.zeros((d, d)); E[i, j] = 1
            acc = np.zeros_like(T)
            for site in range(n):
                acc += np.moveaxis(np.tensordot(E, T, axes=([1], [site])), 0, site)
            out[(i, j)] = V.T @ acc.reshape(d ** n, D)
    return out


def casimir_projectors(n, V):
    """Projectors Pi_k (k=0..n) on End(Sym^n) (row-major vec) from the adjoint sl3 Casimir."""
    D = V.shape[1]
    G = collective(n, V)
    I = np.eye(D)
    ad = {key: np.kron(g, I) - np.kron(I, g.T) for key, g in G.items()}
    Cas = sum(ad[(i, j)] @ ad[(j, i)] for i in range(d) for j in range(d))
    Cas = (Cas + Cas.conj().T) / 2
    w, U = np.linalg.eigh(Cas)
    vals = []
    for x in w:
        if not vals or abs(x - vals[-1][0]) > 1e-6:
            vals.append([x, 1])
        else:
            vals[-1][1] += 1
    assert len(vals) == n + 1, vals
    P = []
    start = 0
    for k, (val, mult) in enumerate(vals):
        assert mult == (k + 1) ** 3, (k, mult)
        Uk = U[:, start:start + mult]
        P.append(Uk @ Uk.conj().T)
        start += mult
    return P, [v[0] for v in vals]


def ptrace_norms(Cfull, n):
    """dict J -> ||Tr_J C||_F^2 for every subset J of sites, brute force on (C^3)^{otimes n}."""
    T = Cfull.reshape((d,) * (2 * n))
    letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
    out = {}
    for r in range(n + 1):
        for J in itertools.combinations(range(n), r):
            ins = list(letters[:n]); outs = list(letters[n:2 * n])
            for j in J:
                outs[j] = ins[j]
            keep = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(outs[i] for i in range(n) if i not in J)
            R = np.einsum(''.join(ins) + ''.join(outs) + '->' + keep, T)
            out[J] = float(np.sum(np.abs(R) ** 2))
    return out


def q_brute(Cfull, n, s):
    return sum((-s) ** len(J) * v for J, v in ptrace_norms(Cfull, n).items())


def gamma_int(n, k, s):
    """Exact gamma_{n,k}(s) = B(n+1,k+2)^{-1} int_0^1 (u-s)^{n-k} u^k (1-u)^{k+1} du, via polynomial expansion."""
    s = Fraction(s)
    m = n - k
    # polynomial coefficients in u
    poly = {}
    for a in range(m + 1):          # (u - s)^m
        ca = comb(m, a) * (-s) ** (m - a)
        for b in range(k + 2):      # (1 - u)^{k+1}
            cb = comb(k + 1, b) * (-1) ** b
            p = a + k + b
            poly[p] = poly.get(p, 0) + ca * cb
    integral = sum(Fraction(c) / (p + 1) for p, c in poly.items())
    B = Fraction(factorial(n) * factorial(k + 1), factorial(n + k + 2))
    return integral / B


def gamma_sum(n, k, s):
    """Finite sum quoted in bosonic-sector-notes 1(b)."""
    s = Fraction(s)
    return sum((-s) ** j * Fraction(comb(n - k, j) * comb(n + k + 2, j), comb(n, j)) for j in range(n - k + 1))
