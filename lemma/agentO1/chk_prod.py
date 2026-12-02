"""agentO1: checks for Theorem P (four-state inequality (O1) for product spectator states) and Lemma W (wedge Ptolemy).
Run: python3 -I chk_prod.py   (from lemma/agentO1/)
Tags:
 [W]   wedge Ptolemy |<a|b><f|c> - <a|c><f|b>| <= |a^b||c^f| + |a^c||b^f|, random + adversarial (d = 2..5)
 [Wd]  the explicit decomposition v = beta c - gamma b = v1 + v2, v1 _|_ c, v2 _|_ b, |v1| <= |a^b|, |v2| <= |a^c|
 [Z]   Z = prod_j (O_j + t W_j) for product states (sector factorisation) vs the full computation (o1lib)
 [S]   u v <= sigma - alpha per site
 [B]   prod_j (sigma_j + (2t-1)_+ alpha_j) <= B_t ;   [Bw]  (2t-1)^k <= w_k
 [E]   prod(1+eps_j) - 1 <= sqrt(E0 E1)
 [P1]  |Z| <= prod_j(sigma_j + (2t-1)_+ alpha_j) + sqrt(e00 e11)  (the strong form)
 [O1]  t|Z| <= t B_t + sqrt(e00 e11)  (the theorem), min slack
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
import o1lib as L

rng = np.random.default_rng(2026)
def unit(v): return v / np.linalg.norm(v)
def rvec(d): return unit(rng.standard_normal(d) + 1j * rng.standard_normal(d))
def wn(x, y): return np.sqrt(max(0.0, 1 - abs(np.vdot(x, y)) ** 2))

# ---------------- [W] wedge Ptolemy
def ptol_gap(a, b, c, f):
    lhs = abs(np.vdot(a, b) * np.vdot(f, c) - np.vdot(a, c) * np.vdot(f, b))
    return lhs - wn(a, b) * wn(c, f) - wn(a, c) * wn(b, f)
worst = -1e9
for d in [2, 3, 4, 5]:
    for _ in range(4000):
        worst = max(worst, ptol_gap(*[rvec(d) for _ in range(4)]))
    def fobj(v, d=d):
        z = (v[:4 * d] + 1j * v[4 * d:]).reshape(4, d); return -ptol_gap(*[unit(w) for w in z])
    for _ in range(60):
        r = minimize(fobj, rng.standard_normal(8 * d), method='Nelder-Mead', options={'maxiter': 6000, 'xatol': 1e-13, 'fatol': 1e-15})
        worst = max(worst, -r.fun)
print(f'[W]  wedge Ptolemy: max (LHS - RHS) over 16000 random + 240 optimised 4-tuples (d=2..5) = {worst:+.2e}  (<= 0)')

wd = 0.0; wb = -1e9
for d in [2, 3, 4]:
    for _ in range(3000):
        a, b, c, f = [rvec(d) for _ in range(4)]
        beta, gamma, r = np.vdot(a, b), np.vdot(a, c), np.vdot(b, c)
        v = beta * c - gamma * b
        x = (r * beta - gamma) / (1 - abs(r) ** 2); y = (beta - gamma * np.conj(r)) / (1 - abs(r) ** 2)
        v1 = x * (b - np.vdot(c, b) * c); v2 = y * (c - np.vdot(b, c) * b)
        wd = max(wd, np.linalg.norm(v - v1 - v2), abs(np.vdot(c, v1)), abs(np.vdot(b, v2)),
                 abs(np.vdot(f, v) - (np.vdot(a, b) * np.vdot(f, c) - np.vdot(a, c) * np.vdot(f, b))))
        wb = max(wb, np.linalg.norm(v1) - wn(a, b), np.linalg.norm(v2) - wn(a, c))
print(f'[Wd] decomposition identities max error {wd:.1e};  max(|v1|-|a^b|, |v2|-|a^c|) = {wb:+.2e} (<= 0)')

# ---------------- product instances
def prod(vs):
    v = np.array([1.0 + 0j])
    for x in vs: v = np.kron(v, x)
    return v

def instance(m, d, kind):
    if kind == 'rand':
        S = [[rvec(d) for _ in range(m)] for _ in range(4)]
    else:   # near one-site / near-equal / structured
        eps = {'near': 0.15, 'mid': 0.6}[kind]
        base = [rvec(d) for _ in range(m)]
        S = [[unit(base[j] + eps * rvec(d)) for j in range(m)] for _ in range(4)]
    return S

wZ = 0; wS = -1e9; wB = -1e9; wE = -1e9; wP = -1e9; wO = -1e9; cnt = 0
for t in [0.3, 0.5, 2 / 3, 1 / np.sqrt(2), 0.9, 1.0]:
    for m, d in [(1, 2), (2, 2), (3, 2), (4, 2), (5, 2), (6, 2), (2, 3), (3, 3)]:
        for kind in ['rand', 'near', 'mid']:
            for _ in range(4):
                S = instance(m, d, kind)
                vecs = [prod(s).reshape((d,) * m) for s in S]
                q = L.quantities(*vecs, m, d, t)
                # per-site data
                zs = []; sig = []; alp = []; eps = []; e0 = []; e1 = []
                for j in range(m):
                    a, b, c, f = S[0][j], S[1][j], S[2][j], S[3][j]
                    O = np.vdot(a, b) * np.vdot(f, c); W = O - np.vdot(a, c) * np.vdot(f, b)
                    zs.append(O + t * W)
                    u, v = abs(np.vdot(a, b)), abs(np.vdot(c, f))
                    s_ = np.sqrt((1 + u * u) * (1 + v * v)) / 2; al = np.sqrt((1 - u * u) * (1 - v * v)) / 2
                    sig.append(s_); alp.append(al)
                    wS = max(wS, u * v - (s_ - al))
                    x0 = t * (1 - abs(np.vdot(a, c)) ** 2); x1 = t * (1 - abs(np.vdot(b, f)) ** 2)
                    e0.append(x0); e1.append(x1); eps.append(np.sqrt(x0 * x1))
                Zp = np.prod(zs)
                wZ = max(wZ, abs(Zp - q['Z']))
                Bp = np.prod([s_ + max(2 * t - 1, 0) * al for s_, al in zip(sig, alp)])
                wB = max(wB, Bp - q['B'])
                E0 = np.prod([1 + x for x in e0]) - 1; E1 = np.prod([1 + x for x in e1]) - 1
                wZ = max(wZ, abs(E0 - q['e00']), abs(E1 - q['e11']))
                wE = max(wE, np.prod([1 + x for x in eps]) - 1 - np.sqrt(max(E0 * E1, 0)))
                wP = max(wP, abs(Zp) - Bp - np.sqrt(max(q['e00'] * q['e11'], 0)))
                wO = max(wO, float(q['gap'])); cnt += 1
print(f'[Z]  max |prod_j(O_j + tW_j) - Z|, |prod(1+e^k_j)-1 - e_kk| = {wZ:.1e}   ({cnt} instances, m=1..6 d=2, m=2,3 d=3, 6 values of t)')
print(f'[S]  max (u v - (sigma - alpha)) per site = {wS:+.2e} (<= 0)')
ks = range(0, 12)
bw = max(max(2 * t - 1, 0) ** k - (t ** k if k % 2 == 0 else t ** (k - 1)) for t in np.linspace(0.01, 1, 200) for k in ks)
print(f'[Bw] max_k,t ((2t-1)_+^k - w_k) = {bw:+.2e} (<= 0);  [B] max (prod(sigma+(2t-1)_+ alpha) - B_t) = {wB:+.2e} (<= 0)')
print(f'[E]  max (prod(1+eps_j) - 1 - sqrt(E0 E1)) = {wE:+.2e} (<= 0)')
print(f'[P1] max (|Z| - prod(sigma+(2t-1)_+alpha) - sqrt(e00 e11)) = {wP:+.2e} (<= 0)')
print(f'[O1] max O1 gap t|Z| - tB_t - sqrt(e00 e11) = {wO:+.2e} (<= 0)')
