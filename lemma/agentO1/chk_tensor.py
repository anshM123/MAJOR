"""agentO1: checks for Proposition A (anchored quadruples satisfy (P1)), Theorem T (tensor stability) and its corollary.
Run: python3 -I chk_tensor.py
 (P1)  |Z| <= B'_t + sqrt(e00 e11),  B'_t = sum_E beta^|E| sqrt(piU_E piV_E),  beta = max(2t-1, 0)
 (O1)  t|Z| <= t B_t + sqrt(e00 e11)
Tags:
 [id]  sum_{E subset S} beta^|E| 2^-|S| = t^|S| (t >= 1/2)
 [A]   anchored quadruples (phi0 = chi0 = product z, phi1, chi1 arbitrary): P1 slack and the chain |Z| <= sum|c_x d_x| t^|x| <= B'
 [mult] Z, 1+e, B' multiplicative over a product cut; [w] B_1 B'_2 <= B (weight inequality w_k1 beta^k2 <= w_{k1+k2})
 [T]   O1(Q1) & P1(Q2) => O1(Q1 (x) Q2): chain values and final gap, for Q1 = half-spectator / generic m1 <= 2, Q2 = products / anchored
 [TP]  P1(Q1) & P1(Q2) => P1(Q1 (x) Q2)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import o1lib as L

rng = np.random.default_rng(77)
def unit(v): return v / np.linalg.norm(v)
def rvec(n): return unit(rng.standard_normal(n) + 1j * rng.standard_normal(n))
def prod(vs):
    v = np.array([1.0 + 0j])
    for x in vs: v = np.kron(v, x)
    return v
def Bprime(q, t):
    b = max(2 * t - 1, 0.0)
    w = np.array([b ** k for k in q['pc']])
    return float(np.sum(w * L.sqrtp(q['piU'], q['piV'])))
def gaps(vecs, m, d, t):
    q = L.quantities(*[v.reshape((d,) * m) for v in vecs], m, d, t)
    ee = np.sqrt(max(q['e00'] * q['e11'], 0))
    return q, abs(q['Z']) - Bprime(q, t) - ee, float(q['gap'])

ts = [0.3, 0.5, 0.6, 2 / 3, 1 / np.sqrt(2), 0.85, 1.0]
# [id]
wid = max(abs(sum(max(2 * t - 1, 0) ** k * __import__('math').comb(s, k) for k in range(s + 1)) / 2 ** s - t ** s)
          for t in np.linspace(0.5, 1, 51) for s in range(0, 15))
print(f'[id] max |sum_E beta^|E| 2^-s - t^s| = {wid:.1e}')

# [A] anchored quadruples
def anchored(m, d):
    z = prod([rvec(d) for _ in range(m)])
    kind = rng.integers(3)
    if kind == 0: p1, c1 = rvec(d ** m), rvec(d ** m)
    elif kind == 1:
        p1 = unit(z + 0.3 * rvec(d ** m)); c1 = unit(z + 0.3 * rvec(d ** m))
    else:
        p1 = L.wst(m, d).reshape(-1); c1 = unit(L.wst(m, d).reshape(-1) + 0.2 * rvec(d ** m))
    return [z, p1, z, c1]
wA = -1e9; nA = 0
for t in ts:
    for m, d in [(1, 2), (2, 2), (3, 2), (4, 2), (5, 2), (2, 3), (3, 3)]:
        for _ in range(8):
            Q = anchored(m, d)
            if rng.random() < 0.5: Q = [Q[1], Q[0], Q[3], Q[2]]     # anchor on the 1-pair instead
            q, p1g, o1g = gaps(Q, m, d, t)
            wA = max(wA, p1g); nA += 1
print(f'[A]  anchored quadruples ({nA}): max P1 gap = {wA:+.2e} (<= 0)')

# [mult], [w], [T], [TP]
def halfspec(m, d):
    ph = rvec(d ** m); c0 = rvec(d ** m)
    c1 = unit(c0 + rng.choice([0.1, 0.5, 2.0]) * rvec(d ** m))
    return [ph, ph, c0, c1]
def generic(m, d):
    base = rvec(d ** m)
    eps = rng.choice([0.1, 0.4, 3.0])
    return [unit(base + eps * rvec(d ** m)) for _ in range(4)]
def productQ(m, d):
    eps = rng.choice([0.2, 0.7, 5.0]); base = [rvec(d) for _ in range(m)]
    return [prod([unit(base[j] + eps * rvec(d)) for j in range(m)]) for _ in range(4)]
wm = 0; ww = -1e9; wT = -1e9; wTc = -1e9; wTP = -1e9; nT = 0
for t in ts:
    for (m1, m2, d) in [(1, 1, 2), (1, 2, 2), (2, 1, 2), (2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 4, 2), (1, 1, 3), (2, 1, 3)]:
        for k1 in ['half', 'gen', 'anch']:
            for k2 in ['prod', 'anch']:
                for _ in range(3):
                    Q1 = {'half': halfspec, 'gen': generic, 'anch': anchored}[k1](m1, d)
                    Q2 = {'prod': productQ, 'anch': anchored}[k2](m2, d)
                    q1, p1g1, o1g1 = gaps(Q1, m1, d, t)
                    q2, p1g2, o1g2 = gaps(Q2, m2, d, t)
                    Q = [np.kron(a, b) for a, b in zip(Q1, Q2)]
                    q, p1g, o1g = gaps(Q, m1 + m2, d, t)
                    wm = max(wm, abs(q['Z'] - q1['Z'] * q2['Z']), abs(1 + q['e00'] - (1 + q1['e00']) * (1 + q2['e00'])),
                             abs(1 + q['e11'] - (1 + q1['e11']) * (1 + q2['e11'])), abs(Bprime(q, t) - Bprime(q1, t) * Bprime(q2, t)))
                    ww = max(ww, q1['B'] * Bprime(q2, t) - q['B'])
                    nT += 1
                    if o1g1 <= 1e-12 and p1g2 <= 1e-12:
                        e1 = np.sqrt(max(q1['e00'] * q1['e11'], 0)); e2 = np.sqrt(max(q2['e00'] * q2['e11'], 0))
                        chain = (q1['B'] + e1 / t) * (Bprime(q2, t) + e2)
                        wTc = max(wTc, abs(q['Z']) - chain, chain - (q['B'] + np.sqrt(max(q['e00'] * q['e11'], 0)) / t))
                        wT = max(wT, o1g)
                    if p1g1 <= 1e-12 and p1g2 <= 1e-12:
                        wTP = max(wTP, p1g)
print(f'[mult] max multiplicativity error (Z, 1+e00, 1+e11, B\') = {wm:.1e}   ({nT} product-cut pairs)')
print(f'[w]  max (B_1 B\'_2 - B) = {ww:+.2e} (<= 0)')
print(f'[T]  O1(Q1) & P1(Q2): max chain violation = {wTc:+.2e} (<= 0), max O1 gap of Q1(x)Q2 = {wT:+.2e} (<= 0)')
print(f'[TP] P1(Q1) & P1(Q2): max P1 gap of Q1(x)Q2 = {wTP:+.2e} (<= 0)')
