"""Exact q_{n,s}(C)/||C||^2 for Dicke-sparse rank-2 C = Y Z^dag at large n (any n), with a derivative-free local search.
Y, Z have their columns supported on a small set of occupations; coefficients are rounded to a 2^-30 grid and q is
evaluated EXACTLY (integer arithmetic, sparse partial-trace recursion in the unnormalised Dicke basis).
usage: python sparse_exact.py n s family nruns maxfev seed
families: 'zero'  : support {0^n, 1^n} + letter-2 leakage states (n-j,0,j),(0,n-j,j),(n-1,1,0),(1,n-1,0),(n-j-1,1,j),(1,n-j-1,j)
          'rand'  : 6 random occupations per side
          'dicke' : balanced qubit Dicke states D(n,a) near n/2 + their letter-2 neighbours"""
import sys, numpy as np
from fractions import Fraction as Fr
from math import comb, factorial, isqrt
from collections import defaultdict
from scipy.optimize import minimize


def mult(al):
    r = factorial(sum(al))
    for x in al: r //= factorial(x)
    return r


def q_sparse(c, n, s):
    """c: dict {(alpha,beta): (re_int, im_int)} = coefficients of |d_alpha><d_beta| (unnormalised). exact Fraction q."""
    cur = c; tot = Fr(0); s = Fr(s)
    for k in range(n + 1):
        F = 0
        for (a, b), (x, y) in cur.items():
            if x or y:
                F += (x * x + y * y) * mult(a) * mult(b)
        tot += comb(n, k) * (-s) ** k * F
        if k == n: break
        nxt = defaultdict(lambda: [0, 0])
        for (a, b), (x, y) in cur.items():
            for i in range(3):
                if a[i] and b[i]:
                    a2 = list(a); a2[i] -= 1; b2 = list(b); b2[i] -= 1
                    e = nxt[(tuple(a2), tuple(b2))]; e[0] += x; e[1] += y
        cur = {k_: tuple(v) for k_, v in nxt.items()}
    return tot


def build(params, SY, SZ, n, bits=30):
    """params -> Gaussian-integer coefficients; normalised-basis amplitudes Y[a] mapped to unnormalised d-basis by /sqrt(mult).
    To stay exact we put the 1/sqrt(mult) into the norm: C = sum_ab Y_a conj(Z_b)/sqrt(mult a mult b)|d_a><d_b|.
    Use instead integer amplitudes on the UNNORMALISED basis directly: x = sum u_a d_a (still a general vector)."""
    m = len(SY); p = len(SZ)
    P = np.round(np.asarray(params) * 2 ** bits).astype(np.int64)
    u = P[:4 * m].reshape(2, 2, m)    # [col, re/im, idx]
    v = P[4 * m:].reshape(2, 2, p)
    c = defaultdict(lambda: [0, 0])
    for col in range(2):
        for i, a in enumerate(SY):
            ur, ui = int(u[col, 0, i]), int(u[col, 1, i])
            if not (ur or ui): continue
            for j, b in enumerate(SZ):
                vr, vi = int(v[col, 0, j]), int(v[col, 1, j])
                # (ur + i ui)(vr - i vi)
                e = c[(a, b)]; e[0] += ur * vr + ui * vi; e[1] += ui * vr - ur * vi
    return {k: tuple(x) for k, x in c.items()}


def norm2(c):
    return sum((x * x + y * y) * mult(a) * mult(b) for (a, b), (x, y) in c.items())


def ratio(params, SY, SZ, n, s):
    c = build(params, SY, SZ, n)
    N = norm2(c)
    if N == 0: return 1.0
    return q_sparse(c, n, s) / N


if __name__ == '__main__':
    n = int(sys.argv[1]); s = Fr(sys.argv[2]); fam = sys.argv[3]; NR = int(sys.argv[4]); MF = int(sys.argv[5]); seed = int(sys.argv[6])
    rng = np.random.default_rng(seed)
    allocc = None
    best = None
    for run in range(NR):
        if fam == 'zero':
            S = [(n, 0, 0), (0, n, 0), (n - 1, 1, 0), (1, n - 1, 0)]
            for j in rng.choice(np.arange(1, n + 1), 3, replace=False):
                S += [(n - j, 0, j), (0, n - j, j)]
            S += [(n - 2, 1, 1), (1, n - 2, 1)]
            SY = SZ = list(dict.fromkeys(S))
        elif fam == 'dicke':
            a0 = n // 2 + int(rng.integers(-3, 4))
            S = [(n - a0, a0, 0), (n - a0 - 1, a0 + 1, 0), (n - a0 + 1, a0 - 1, 0), (n - a0 - 1, a0, 1), (n - a0, a0 - 1, 1),
                 (n - a0 - 2, a0, 2)]
            SY = SZ = S
        else:
            def ro():
                e1 = int(rng.integers(0, n + 1)); e2 = int(rng.integers(0, n + 1 - e1)); return (n - e1 - e2, e1, e2)
            SY = [ro() for _ in range(6)]; SZ = [ro() for _ in range(6)]
        # scale-free start: amplitudes on the unnormalised basis ~ 1/sqrt(mult) (normalised Dicke amplitudes ~ N(0,1))
        wY = np.array([mult(a) for a in SY], float) ** -0.5; wZ = np.array([mult(a) for a in SZ], float) ** -0.5
        wY /= wY.max(); wZ /= wZ.max()
        def unpack_scale(x):
            m = len(SY); p = len(SZ)
            u = x[:4 * m].reshape(2, 2, m) * wY; v = x[4 * m:].reshape(2, 2, p) * wZ
            return np.concatenate([u.ravel(), v.ravel()])
        f = lambda x: float(ratio(unpack_scale(x), SY, SZ, n, s))
        x0 = rng.standard_normal(4 * (len(SY) + len(SZ)))
        if fam == 'zero':  # start at the zero |0^n><0^n| - (-1)^n |1^n><1^n| plus noise
            m = len(SY); x0 = 0.05 * x0
            x0[0 * 2 * m + 0 * m + 0] += 1; x0[4 * m + 0 * 2 * m + 0 * m + 0] += 1
            x0[1 * 2 * m + 0 * m + 1] += 1; x0[4 * m + 1 * 2 * m + 0 * m + 1] += -(-1) ** n
        r = minimize(f, x0, method='Nelder-Mead', options={'maxfev': MF, 'xatol': 1e-9, 'fatol': 1e-18, 'adaptive': True})
        print(f"n={n} s={s} fam={fam} run {run}: start {f(x0):+.4e} -> exact min {r.fun:+.6e} ({r.nfev} evals)", flush=True)
        if best is None or r.fun < best: best = r.fun
    print(f"BEST n={n} s={s} fam={fam}: {best:+.6e}")
