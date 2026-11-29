"""Exact check (Gaussian rationals) of the coherent-state Rayleigh quotient of the operator A_N of
whole-problem-routes/README.md, Section 4, computed from its DEFINITION as a differential operator:

    A_N = sum_S (-1/2)^{|S|} C_{S^c},   C_{S^c} = - sum_{i<j} L_{ij,S}^2,
    L_{ij,S} = sum_a (x_{ai} d_{aj} - x_{aj} d_{ai})   (a: index of V_S, i, j: indices of V_{S^c}).

Claim (Z.md, Lemma 1): for w = u + i v in C^{3^N} with w.w = 0 (u perp v, |u| = |v|), f_w = (w.x)^m is harmonic and

    <f_w, A_N f_w> / <f_w, f_w> = m[(5/2)^N - 2^{-N}] + 2 m (m-1) q_N(u^v) / |w|^4,

with u^v = u v^T - v u^T and q_N(J) = sum_S (-1/2)^{|S|} ||Tr_S J||_F^2.  The inner product is the Fischer product
<f, g> = sum_alpha alpha! conj(f_alpha) g_alpha, which on each H_m is a constant multiple of the L^2(sphere) product.
Here everything (polynomial expansion, operator, Fischer product, q_N) is computed exactly from scratch; nothing uses
the replica formula H(iii).  A control replaces the coefficient 2 by 2 + 1/7 and must FAIL.
"""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import factorial
import random, sys

# ---------------- Gaussian rationals as (re, im) pairs of Fractions
def gmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def gadd(a, b): return (a[0] + b[0], a[1] + b[1])
def gconj(a): return (a[0], -a[1])
ZERO = (Fr(0), Fr(0))

def padd(P, Q, c=(Fr(1), Fr(0))):
    R = dict(P)
    for k, v in Q.items():
        nv = gadd(R.get(k, ZERO), gmul(c, v))
        if nv == ZERO: R.pop(k, None)
        else: R[k] = nv
    return R

def x_d(P, p, q):
    """apply x_p d_q to polynomial P (dict: exponent tuple -> coeff)."""
    R = {}
    for e, c in P.items():
        if e[q] == 0: continue
        ne = list(e); k = ne[q]; ne[q] -= 1; ne[p] += 1; ne = tuple(ne)
        v = gadd(R.get(ne, ZERO), (c[0]*k, c[1]*k))
        if v == ZERO: R.pop(ne, None)
        else: R[ne] = v
    return R

def L_apply(P, pairs):
    """pairs: list of (p, q, sign) ; returns sum sign * x_p d_q P"""
    R = {}
    for p, q, s in pairs:
        R = padd(R, x_d(P, p, q), (Fr(s), Fr(0)))
    return R

def laplacian(P, n):
    R = {}
    for e, c in P.items():
        for q in range(n):
            if e[q] >= 2:
                ne = list(e); k = e[q]*(e[q]-1); ne[q] -= 2; ne = tuple(ne)
                R[ne] = gadd(R.get(ne, ZERO), (c[0]*k, c[1]*k))
    return {k: v for k, v in R.items() if v != ZERO}

def fischer(P, Q):
    s = ZERO
    for e, c in P.items():
        if e in Q:
            w = 1
            for k in e: w *= factorial(k)
            t = gmul(gconj(c), Q[e]); s = gadd(s, (t[0]*w, t[1]*w))
    return s

def power_linear(w, m):
    """(w.x)^m as a polynomial."""
    n = len(w)
    P = {tuple([0]*n): (Fr(1), Fr(0))}
    for _ in range(m):
        R = {}
        for e, c in P.items():
            for p in range(n):
                if w[p] == ZERO: continue
                ne = list(e); ne[p] += 1; ne = tuple(ne)
                R[ne] = gadd(R.get(ne, ZERO), gmul(c, w[p]))
        P = {k: v for k, v in R.items() if v != ZERO}
    return P

# ---------------- index bookkeeping on V = (R^3)^{(x)N}
def flat(digits):
    r = 0
    for d in digits: r = 3*r + d
    return r

def A_apply(P, N):
    """A_N P from the definition."""
    total = {}
    for k in range(N + 1):
        for S in combinations(range(N), k):
            Sc = [s for s in range(N) if s not in S]
            if not Sc: continue            # C_{empty} = 0 (no rotations of R^1)
            r = 3 ** len(Sc)
            CP = {}
            for i in range(r):
                for j in range(i + 1, r):
                    di = [(i // 3 ** (len(Sc) - 1 - t)) % 3 for t in range(len(Sc))]
                    dj = [(j // 3 ** (len(Sc) - 1 - t)) % 3 for t in range(len(Sc))]
                    pairs = []
                    for a in product(range(3), repeat=len(S)):
                        full_i = [0]*N; full_j = [0]*N
                        for t, s in enumerate(S): full_i[s] = a[t]; full_j[s] = a[t]
                        for t, s in enumerate(Sc): full_i[s] = di[t]; full_j[s] = dj[t]
                        I, J = flat(full_i), flat(full_j)
                        pairs += [(I, J, 1), (J, I, -1)]
                    LP = L_apply(L_apply(P, pairs), pairs)
                    CP = padd(CP, LP, (Fr(-1), Fr(0)))
            total = padd(total, CP, (Fr(-1, 2) ** k, Fr(0)))
    return total

def qN_skew(u, v, N):
    n = 3 ** N
    J = [[u[i]*v[j] - v[i]*u[j] for j in range(n)] for i in range(n)]
    tot = Fr(0)
    for k in range(N + 1):
        for S in combinations(range(N), k):
            Sc = [s for s in range(N) if s not in S]
            r = 3 ** len(Sc)
            T = {}
            for I in range(n):
                dI = [(I // 3 ** (N - 1 - t)) % 3 for t in range(N)]
                for a in product(range(3), repeat=len(S)):
                    pass
            # direct: (Tr_S J)_{(i),(j)} = sum_a J[(a,i),(a,j)]
            for I in range(n):
                dI = [(I // 3 ** (N - 1 - t)) % 3 for t in range(N)]
                for Jx in range(n):
                    dJ = [(Jx // 3 ** (N - 1 - t)) % 3 for t in range(N)]
                    if any(dI[s] != dJ[s] for s in S): continue
                    key = (tuple(dI[s] for s in Sc), tuple(dJ[s] for s in Sc))
                    T[key] = T.get(key, Fr(0)) + J[I][Jx]
            tot += Fr(-1, 2) ** k * sum(t * t for t in T.values())
    return tot

def random_null(n, rng):
    """integer u, v with u.v = 0 and |u| = |v| (search)."""
    while True:
        u = [rng.randint(-2, 2) for _ in range(n)]
        nu = sum(t*t for t in u)
        if nu == 0: continue
        for _ in range(20000):
            v = [rng.randint(-2, 2) for _ in range(n)]
            if sum(a*b for a, b in zip(u, v)) == 0 and sum(t*t for t in v) == nu:
                return u, v

def main():
    rng = random.Random(12345)
    allok = True
    cases = [(1, m) for m in (1, 2, 3, 4, 5)] + [(2, m) for m in (1, 2, 3, 4)] + [(3, m) for m in (1, 2, 3)]
    for N, m in cases:
        n = 3 ** N
        u, v = random_null(n, rng)
        w = [(Fr(a), Fr(b)) for a, b in zip(u, v)]
        f = power_linear(w, m)
        harm = (laplacian(f, n) == {})
        Af = A_apply(f, N)
        harmA = (laplacian(Af, n) == {})
        num = fischer(f, Af); den = fischer(f, f)
        assert num[1] == 0 and den[1] == 0
        R = num[0] / den[0]
        w2 = sum(Fr(a*a + b*b) for a, b in zip(u, v))
        q = qN_skew([Fr(a) for a in u], [Fr(b) for b in v], N)
        pred = m * (Fr(5, 2) ** N - Fr(1, 2) ** N) + 2 * m * (m - 1) * q / w2 ** 2
        ctrl = m * (Fr(5, 2) ** N - Fr(1, 2) ** N) + (2 + Fr(1, 7)) * m * (m - 1) * q / w2 ** 2
        ok = harm and harmA and R == pred
        allok &= ok
        print(f"N={N} m={m}: harmonic f={harm}, A f harmonic={harmA}, R={R}, formula={pred}, "
              f"q_N(u^v)/|w|^4={q / w2**2}  {'PASS' if ok else 'FAIL'}; control "
              f"{'FAIL (as it should)' if (m > 1 and ctrl != R) or m == 1 else 'PASSED?!'}")
        sys.stdout.flush()
    print("ALL PASS" if allok else "SOME FAIL")

if __name__ == "__main__":
    main()
