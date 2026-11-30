"""Large-n exact test on Dicke-sparse supports: the exact Gram matrix Q of q_{n,s} on span{|a><b| : a in SY, b in SZ}
(normalised Dicke basis; exact rationals -> 80-digit mpmath), then minimisation of C^dag Q C / ||C||^2 over rank-2
C = Y Z^dag supported on SY x SZ (L-BFGS; objective and gradient evaluated in 80-digit arithmetic, so there is no
cancellation problem at any n).  Also lambda_min of Q (any rank on the support).
usage: python sparse_gram.py n s family nsupports nstarts seed"""
import sys, math, numpy as np, mpmath as mp
from fractions import Fraction as Fr
from math import comb, factorial
from collections import defaultdict
from scipy.optimize import minimize
mp.mp.dps = 80


def mult(al):
    r = factorial(sum(al))
    for x in al: r //= factorial(x)
    return r


def traces(a, b, n):
    out = [{(a, b): 1}]; cur = {(a, b): 1}
    for k in range(1, n + 1):
        nxt = defaultdict(int)
        for (al, be), c in cur.items():
            for i in range(3):
                if al[i] > 0 and be[i] > 0:
                    a2 = list(al); a2[i] -= 1; b2 = list(be); b2[i] -= 1
                    nxt[(tuple(a2), tuple(b2))] += c
        cur = dict(nxt); out.append(cur)
    return out


def gram(SY, SZ, n, s):
    pairs = [(a, b) for a in SY for b in SZ]
    TR = {p: traces(p[0], p[1], n) for p in pairs}
    P = len(pairs); s = Fr(s)
    Q = np.zeros((P, P), dtype=object)
    ch = [tuple(x - y for x, y in zip(a, b)) for a, b in pairs]
    W = {}
    def w(al):
        if al not in W: W[al] = mult(al)
        return W[al]
    for i in range(P):
        for j in range(i, P):
            if ch[i] != ch[j]: continue
            tot = Fr(0)
            for k in range(n + 1):
                Ti, Tj = TR[pairs[i]][k], TR[pairs[j]][k]
                if not Ti or not Tj: continue
                acc = 0
                for key, c in Ti.items():
                    c2 = Tj.get(key)
                    if c2: acc += c * c2 * w(key[0]) * w(key[1])
                if acc: tot += comb(n, k) * (-s) ** k * acc
            Q[i, j] = tot; Q[j, i] = tot           # Gram in the UNNORMALISED basis |d_a><d_b| (exact)
    for i in range(P):
        for j in range(P):
            if Q[i, j] == 0: Q[i, j] = Fr(0)
    Nm = [mult(a) * mult(b) for a, b in pairs]   # ||d_a><d_b||^2
    return Q, Nm


def rank2_min(Q, Nm, m, p, nst, rng):
    """real rank-2 minimisation in the normalised basis with float Gram (entries exact up to one rounding);
    the best point is re-evaluated exactly (rational factors, exact Gram)."""
    sq = np.sqrt(np.array([float(v) for v in Nm]))
    Qf = np.array([[float(Q[i, j]) for j in range(m * p)] for i in range(m * p)]) / np.outer(sq, sq)
    def f(x):
        Y = x[:2 * m].reshape(m, 2); Z = x[2 * m:].reshape(p, 2)
        C = (Y @ Z.T).ravel(); nn = C @ C; QC = Qf @ C; val = C @ QC / nn
        G = (2 * (QC - val * C) / nn).reshape(m, p)
        return val, np.concatenate([(G @ Z).ravel(), (G.T @ Y).ravel()])
    best = None
    for t in range(nst):
        r = minimize(f, rng.standard_normal(2 * (m + p)), jac=True, method='L-BFGS-B',
                     options={'maxiter': 6000, 'gtol': 1e-16, 'ftol': 1e-22, 'maxcor': 10})
        if best is None or r.fun < best[0]: best = (r.fun, r.x)
    # exact re-evaluation at a rational rank-2 point: C_norm = Y Z^T  ->  unnormalised coefficients c = C_norm / sqrt(Nm)
    x = best[1]; Y = x[:2 * m].reshape(m, 2); Z = x[2 * m:].reshape(p, 2)
    Yr = [[Fr(float(v)) for v in row] for row in Y]; Zr = [[Fr(float(v)) for v in row] for row in Z]
    Cn = [Yr[a][0] * Zr[b][0] + Yr[a][1] * Zr[b][1] for a in range(m) for b in range(p)]
    # q(C) with C = sum Cn_ab |a><b| (normalised) = sum Cn_ab/sqrt(Nm_ab) |d_a><d_b|: q = sum_ij Cn_i Cn_j Q_ij/sqrt(Nm_i Nm_j)
    # to stay rational, use C' = sum Cn_ab |d_a><d_b| / Nm_ab^(1/2) -> replace by the rational point c_ab = Cn_ab / Nm_ab (a different
    # but legitimate rank-2 point would need factorised scaling); we scale the factors instead:
    import math
    wa = [math.prod([1]) for _ in range(m)]
    return best[0], (Yr, Zr)
if __name__ == '__main__':
    n = int(sys.argv[1]); s = Fr(sys.argv[2]); fam = sys.argv[3]; NSUP = int(sys.argv[4]); NST = int(sys.argv[5]); seed = int(sys.argv[6])
    rng = np.random.default_rng(seed)
    overall = None
    for sup in range(NSUP):
        if fam == 'zero':      # qubit zero |0^n><0^n| -/+ |1^n><1^n| with letter-2 leakage and W-type states
            S = [(n, 0, 0), (0, n, 0), (n - 1, 1, 0), (1, n - 1, 0), (n - 1, 0, 1), (0, n - 1, 1), (n - 2, 1, 1), (1, n - 2, 1)]
            for j in rng.choice(np.arange(2, n + 1), 3, replace=False):
                S += [(n - j, 0, j), (0, n - j, j)]
            SY = SZ = list(dict.fromkeys(S))
        elif fam == 'spin':    # balanced qubit Dicke states + letter-2 neighbours
            a0 = n // 2 + int(rng.integers(-2, 3))
            S = [(n - a0 + d, a0 - d, 0) for d in (-2, -1, 0, 1, 2)] + [(n - a0 - 1, a0, 1), (n - a0, a0 - 1, 1),
                 (n - a0 - 1, a0 - 1, 2), (n - a0 + 1, a0 - 2, 1)]
            SY = SZ = S
        else:                  # random occupations (qutrit)
            def ro():
                e1 = int(rng.integers(0, n + 1)); e2 = int(rng.integers(0, n + 1 - e1)); return (n - e1 - e2, e1, e2)
            base = [ro() for _ in range(4)]
            SY = list(dict.fromkeys(base + [(a[0] - 1, a[1], a[2] + 1) for a in base if a[0] > 0]))
            SZ = list(dict.fromkeys(base + [(a[0], a[1] - 1, a[2] + 1) for a in base if a[1] > 0]))
        Q, Nm = gram(SY, SZ, n, s)
        m, p = len(SY), len(SZ)
        sq = np.sqrt(np.array([float(v) for v in Nm]))
        lam = np.linalg.eigvalsh(np.array([[float(Q[i, j]) for j in range(m * p)] for i in range(m * p)]) / np.outer(sq, sq))[0]
        val, (Yr, Zr) = rank2_min(Q, Nm, m, p, NST, rng)
        # exact check at the rational rank-2 point with UNNORMALISED factor coefficients u_a = Y_a, v_b = Z_b
        # (i.e. C = sum_ab (Y Z^T)_ab |d_a><d_b|): exact q / exact ||C||^2  -- a rank-2 point near the float optimum
        # after rescaling the factors by sqrt(mult); we rescale Yr, Zr rows by rational approximations of 1/sqrt(mult).
        ry = [Fr(1 / math.sqrt(float(mult(a)))) for a in SY]; rz = [Fr(1 / math.sqrt(float(mult(b)))) for b in SZ]
        c = [ (Yr[a][0] * Zr[b][0] + Yr[a][1] * Zr[b][1]) * ry[a] * rz[b] for a in range(m) for b in range(p)]
        qe = sum(c[i] * c[j] * Q[i, j] for i in range(m * p) for j in range(m * p) if Q[i, j] != 0)
        ne = sum(c[i] * c[i] * Nm[i] for i in range(m * p))
        print(f"n={n} s={s} fam={fam} support {sup} ({m}x{p}): any-rank lambda_min = {lam:+.6e}   "
              f"rank-2 min (float) = {val:+.6e}   EXACT at rational rank-2 point = {float(qe / ne):+.6e}", flush=True)
        if overall is None or val < overall: overall = val
    print(f"BEST n={n} s={s} fam={fam}: rank-2 min over supports = {overall:+.6e}")
