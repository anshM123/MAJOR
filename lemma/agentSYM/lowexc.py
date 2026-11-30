"""Exact q on the L-excitation subspace (operators |alpha><beta| with alpha_0, beta_0 >= n - L) at any n.
Sparse exact recursion in the unnormalised Dicke basis (Tr_1 |d_a><d_b| = sum_i |d_{a-e_i}><d_{b-e_i}|); the support
stays inside the L-excitation set of each level, so the cost is independent of n (times n levels).

Builds the exact Gram matrix Qn of q (in the NORMALISED basis |alpha><beta|), block-diagonal in the torus charge
alpha - beta, scales it by (1-s)^{-(n-2)}, and reports
  * lambda_min over the whole L-excitation operator space (any rank),
  * the rank-2 minimum over the subspace (L-BFGS on the scaled matrix, many starts),
  * the 2x2 family value lambda_min(M_n).
usage: python lowexc.py n s L nstarts"""
import sys, numpy as np
from fractions import Fraction as Fr
from math import comb, factorial, sqrt
from collections import defaultdict
from scipy.optimize import minimize
import mpmath as mp

mp.mp.dps = 60


def mult(al):
    r = factorial(sum(al))
    for x in al: r //= factorial(x)
    return r


def exc_basis(n, L):
    return [(n - e1 - e2, e1, e2) for e1 in range(L + 1) for e2 in range(L + 1 - e1)]


def traces(a, b, n):
    """list over k of sparse dict {(alpha,beta): int} for Tr_[k] |d_a><d_b|"""
    out = [{(a, b): 1}]
    cur = {(a, b): 1}
    for k in range(1, n + 1):
        nxt = defaultdict(int)
        for (al, be), c in cur.items():
            for i in range(3):
                if al[i] > 0 and be[i] > 0:
                    a2 = list(al); a2[i] -= 1; b2 = list(be); b2[i] -= 1
                    nxt[(tuple(a2), tuple(b2))] += c
        cur = dict(nxt); out.append(cur)
    return out


def gram(n, s, L):
    Bs = exc_basis(n, L)
    pairs = [(a, b) for a in Bs for b in Bs]
    # group by charge
    charge = defaultdict(list)
    for idx, (a, b) in enumerate(pairs):
        charge[tuple(x - y for x, y in zip(a, b))].append(idx)
    TR = {p: traces(p[0], p[1], n) for p in pairs}
    W = {}
    def w(al):
        if al not in W: W[al] = mult(al)
        return W[al]
    P = len(pairs)
    Q = np.zeros((P, P))
    s = Fr(s)
    scale = (1 - s) ** (n - 2)
    for ch, idxs in charge.items():
        for i in idxs:
            for j in idxs:
                if j < i: continue
                tot = Fr(0)
                Ti, Tj = TR[pairs[i]], TR[pairs[j]]
                for k in range(n + 1):
                    acc = 0
                    for key, c in Ti[k].items():
                        c2 = Tj[k].get(key)
                        if c2: acc += c * c2 * w(key[0]) * w(key[1])
                    if acc: tot += comb(n, k) * (-s) ** k * acc
                # normalised basis: |a><b| = |d_a><d_b| / sqrt(mult a mult b)
                nrm = mult(pairs[i][0]) * mult(pairs[i][1]) * mult(pairs[j][0]) * mult(pairs[j][1])
                val = mp.mpf(tot.numerator) / tot.denominator / mp.sqrt(nrm) / (mp.mpf(scale.numerator) / scale.denominator)
                Q[i, j] = Q[j, i] = float(val)
    return Q, pairs, Bs


if __name__ == '__main__':
    n = int(sys.argv[1]); s = Fr(sys.argv[2]); L = int(sys.argv[3]); NS = int(sys.argv[4])
    Q, pairs, Bs = gram(n, s, L)
    D = len(Bs)
    lam_all = np.linalg.eigvalsh(Q)[0]
    sf = float(s)
    M = np.array([[(1 - sf) ** 2, -sf * (1 - sf)], [-sf * (1 - sf), ((1 - sf) ** 2 + (n - 1) * (1 + sf * sf)) / n]])
    lam2 = np.linalg.eigvalsh(M)[0]
    rng = np.random.default_rng(L)
    def f(x):
        Y = x[:2 * D].reshape(D, 2); Z = x[2 * D:].reshape(D, 2)
        C = (Y @ Z.T).ravel(); nn = C @ C
        QC = Q @ C; val = C @ QC / nn
        G = (2 * (QC - val * C) / nn).reshape(D, D)
        return val, np.concatenate([(G @ Z).ravel(), (G.T @ Y).ravel()])
    best = np.inf
    for t in range(NS):
        r = minimize(f, rng.standard_normal(4 * D), jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-15})
        best = min(best, r.fun)
    print(f"n={n} s={s} L={L} (dim {D}^2): scaled by (1-s)^(n-2):  any-rank min = {lam_all:.8f}   rank-2 min (real, {NS} starts) = {best:.8f}"
          f"   span{{0^n,W}} value = {lam2:.8f}   limit 1-s+s^2-s*sqrt(1+(1-s)^2) = {1-sf+sf*sf-sf*np.sqrt(1+(1-sf)**2):.8f}", flush=True)
