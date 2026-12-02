"""Exact refutations of the pattern-level splits (PROOF.md Proposition 3) and the CE_tw basis form (Proposition 2).
GHZ_n: u = v = (|0^n>, |1^n>).  Closed forms vs direct numerics.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from math import comb
from scipy.optimize import minimize
import ovr, twb

def split_values(Q, sU, sV, n, t):
    lam = 1 + 2 * t; pc = ovr.popcount(n); g = ovr.gval; I = np.eye(4)
    lvl = [Q[pc == k].sum(0) for k in range(n + 1)]
    B = ovr.Bt(sU, sV, n, t); A = ovr.Aop(Q, n, t)
    N = sum(k * lvl[k] for k in range(n + 1))
    Phi = 2 * t * (I - Q[0]) + 2 * t * lam * (N - (I - Q[0]))
    r = [lam ** k - 1 - 2 * t - 2 * t * lam * (k - 1) if k >= 1 else 0 for k in range(n + 1)]
    R = sum(r[k] * lvl[k] for k in range(n + 1))
    S = [sum(lvl[k] for k in range(m, n + 1)) for m in range(n + 1)]
    ex = lambda G: -G / (2 * t) - B
    return dict(true=ex(g(A)), lvl=ex(sum((lam ** k - 1) * g(lvl[k]) for k in range(1, n + 1))),
                lin=ex(g(Phi) + g(R)), tail=-sum(lam ** (m - 1) * g(S[m]) for m in range(1, n + 1)) - B,
                gR=g(R), B=B)

t = 2 / 3
print('GHZ_n at t = 2/3: numeric vs closed form  (excess > 0 means the split FAILS on GHZ_n)')
worst = 0
for n in range(3, 9):
    f = (ovr.ket('0' * n), ovr.ket('1' * n), ovr.ket('0' * n), ovr.ket('1' * n))
    Q, sU, sV = ovr.law_np(*f, n, 2)
    v = split_values(Q, sU, sV, n, t)
    B = ((1 + t) ** n - (1 - t) ** n) / (2 ** n * t)
    cf = dict(true=t ** (n - 1) - B, lvl=((1 + t) ** n - 1) / t - B, tail=(1 + t) ** (n - 1) - B,
              lin=(2 ** (3 - n) * t ** 2 + 2 ** (1 - n) * abs((-2 * t) ** n - 4 * t ** 2)) / (2 * t) - B,
              gR=-2 ** (1 - n) * abs((-2 * t) ** n - 4 * t ** 2), B=B)
    err = max(abs(v[k] - cf[k]) for k in cf); worst = max(worst, err)
    print(f'  n={n}: true {v["true"]:+.4f}  level/parity {v["lvl"]:+.4f}  tail {v["tail"]:+.4f}  lin {v["lin"]:+.4f}'
          f'   |numeric - closed form| = {err:.1e}')
print(f'[R1] max |numeric - closed form| over n = 3..8: {worst:.1e}')
# GHZ_3 exact rationals
print('[R2] GHZ_3, t = 2/3 exact: g(Phi) = -4/9, g(R) = -28/27, B_t = 31/36, lin excess = 10/9 - 31/36 = 1/4;'
      ' remainder vs its own budget: g(R) + 2t*t^2*sigma_123 = -28/27 + 4/27 = -8/9')
f = (ovr.ket('000'), ovr.ket('111'), ovr.ket('000'), ovr.ket('111'))
Q, sU, sV = ovr.law_np(*f, 3, 2); v = split_values(Q, sU, sV, 3, t)
print(f'      numeric: lin {v["lin"]:.12f} (1/4 = 0.25), gR {v["gR"]:.12f} (-28/27 = {-28/27:.12f}), B {v["B"]:.12f} (31/36 = {31/36:.12f})')

# ---------------- Proposition 2: CE_tw basis form ----------------
# g(A) = 2 min over U(2) x U(2) of ( sqrt(a b) - |z| ),  a = A_{00,00}, b = A_{11,11}, z = A_{01,10} in the rotated bases
def u2(p):
    a, b, c, dph = p
    return np.array([[np.cos(a) * np.exp(1j * b), np.sin(a) * np.exp(1j * c)],
                     [-np.sin(a) * np.exp(-1j * c), np.cos(a) * np.exp(-1j * b)]]) * np.exp(1j * dph)
def ce(p, A):
    W = np.kron(u2(p[:4]), u2(p[4:]))
    Ar = W.conj().T @ A @ W
    return np.sqrt(max(Ar[0, 0].real, 0) * max(Ar[3, 3].real, 0)) - abs(Ar[1, 2])
rng = np.random.default_rng(3); worst = 0
for n, d in [(3, 2), (4, 2), (3, 3)]:
    for trial in range(4):
        fr = ovr.rand_frame(n, d, rng) if trial < 3 else list(ovr.all_families(n, d).values())[trial]
        Q, sU, sV = ovr.law_np(*fr, n, d)
        A = ovr.Aop(Q, n, t)
        best = min(minimize(ce, rng.uniform(0, 2 * np.pi, 8), args=(A,), method='Nelder-Mead',
                            options={'maxiter': 20000, 'xatol': 1e-12, 'fatol': 1e-13}).fun for _ in range(25))
        worst = max(worst, abs(2 * best - ovr.gval(A)))
print(f'[C1] max |g(A) - 2 min_bases (sqrt(ab) - |z|)| over 12 frames = {worst:.1e}')
