"""Exact generating-function evaluation of the 'spiked Dicke' projector family for large odd n.

  C = |u0><u0| + |u1><u1|,  u0 = a|s*> + b D_k,  u1 = F u0 = a|t*> + b D_{n-k},
  s* = 1^k 0^(n-k), t* = F s*, k = (n+1)/2, D_j = sum_{|x|=j} |x>  (unnormalised Dicke sum).

K_{(c,e),(c',e')} = <u_c u_e | W | u_c' u_e'> is a quartic form in (a,b) whose coefficients are the
integers M(types) = <p q|5^n W|r t>, p,q,r,t in {s*, t*, D_k, D_{n-k}}, computed exactly as
coefficients of m_A^k m_B^(n-k), m = per-site generating polynomial of 5(I - (2/5)Swap).
"""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools, time
from fractions import Fraction as Fr
from math import comb

# per-site weights 5*w(p,q,r,t): identity part (p,q,p,q), swap part -2*(p,q,q,p)
w5 = {}
for p, q, r, t in itertools.product([0, 1], repeat=4):
    val = 5 * ((p == r) and (q == t)) - 2 * ((p == t) and (q == r))
    if val: w5[(p, q, r, t)] = val

def block_poly(fixed, L):
    """fixed: tuple of 4 entries, each 0/1 (fixed bit) or None (Dicke slot -> variable).
    Returns dict exponent-tuple(over Dicke slots) -> int, for m^L."""
    var = [i for i in range(4) if fixed[i] is None]
    mono = {}
    for bits, val in w5.items():
        if all(fixed[i] is None or fixed[i] == bits[i] for i in range(4)):
            e = tuple(bits[i] for i in var)
            mono[e] = mono.get(e, 0) + val
    P = {tuple([0] * len(var)): 1}
    for _ in range(L):
        Q = {}
        for e, c in P.items():
            for f, d in mono.items():
                g = tuple(x + y for x, y in zip(e, f))
                Q[g] = Q.get(g, 0) + c * d
        P = Q
    return P

_cache = {}
def bp(fixed, L):
    key = (fixed, L)
    if key not in _cache: _cache[key] = block_poly(fixed, L)
    return _cache[key]

def Mval(types, n):
    """types: 4 slot types among 'S','T','DK','DN'. Returns <p q|5^n W|r t> exactly."""
    k = (n + 1) // 2
    fA = tuple(1 if t == 'S' else 0 if t == 'T' else None for t in types)
    fB = tuple(0 if t == 'S' else 1 if t == 'T' else None for t in types)
    tgt = tuple(k if t == 'DK' else n - k for t in types if t in ('DK', 'DN'))
    PA = bp(fA, k); PB = bp(fB, n - k)
    tot = 0
    for e, c in PA.items():
        f = tuple(x - y for x, y in zip(tgt, e))
        if f in PB: tot += c * PB[f]
    return tot

def Kmatrix(n, a, b):
    """exact K (Fractions) for given rational a, b, and N = ||C||^2."""
    comps = [[('S', a), ('DK', b)], [('T', a), ('DN', b)]]   # u0, u1
    Mc = {}
    K = [[Fr(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            c, e = divmod(i, 2); c2, e2 = divmod(j, 2)
            tot = 0
            for (tp, cp), (tq, cq), (tr, cr), (tt, ct) in itertools.product(comps[c], comps[e], comps[c2], comps[e2]):
                key = (tp, tq, tr, tt)
                if key not in Mc: Mc[key] = Mval(key, n)
                tot += Fr(cp) * cq * cr * ct * Mc[key]
            K[i][j] = tot / 5 ** n
    k = (n + 1) // 2
    nu = a * a + 2 * a * b + b * b * comb(n, k)    # ||u0||^2 = ||u1||^2
    N = 2 * Fr(nu) ** 2
    return K, N

def ratio(n, a, b):
    K, N = Kmatrix(n, a, b)
    Kf = np.array([[float(x) for x in row] for row in K])
    from ptlib import B, F, r
    q = float(sum(K[i][[0, 2, 1, 3][i]] for i in range(4)))
    R = (B.conj().T @ Kf @ B).real
    ev = np.linalg.eigvalsh(R); mu = r ** n / 3
    return ev[0] / q, q / (mu * float(N)), ev / (mu * float(N))

if __name__ == '__main__':
    n = int(sys.argv[1]); t0 = time.time()
    k = (n + 1) // 2
    from scipy.optimize import minimize_scalar
    # parametrise a = x * sqrt(C(n,k)) * b  (spike weight relative to the Dicke norm), b = 1
    sc = comb(n, k) ** 0.5
    g = lambda x: -ratio(n, Fr(x * sc).limit_denominator(10 ** 12), 1)[0]
    res = minimize_scalar(g, bounds=(0.05, 5), method='bounded', options={'xatol': 1e-5})
    rt, qq, ev = ratio(n, Fr(res.x * sc).limit_denominator(10 ** 12), 1)
    print('n=%d spike x=a/(b sqrt C(n,k))=%.4f  lmin/q=%.5f  q/(mu N)=%.4f  R eig/(mu N)=%s  (%.0fs)' % (n, res.x, rt, qq, np.round(ev, 3), time.time() - t0), flush=True)
