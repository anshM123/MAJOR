"""Checks for Proposition 1 (one-site core (x) arbitrary spectator), every step, random instances.
u_k = a_k (x) phi,  v_k = b_k (x) chi  (a, b orthonormal 2-frames at site A; phi, chi unit on m sites)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
rng = np.random.default_rng(7)
def rc(*s): return rng.standard_normal(s) + 1j * rng.standard_normal(s)
def unit(x): return x / np.linalg.norm(x)
def onb2(d):
    Q, _ = np.linalg.qr(rc(d, 2)); return [Q[:, 0], Q[:, 1]]
def ptrace_keep(psi, m, d, keep):
    T = psi.reshape((d,) * m); rest = [i for i in range(m) if i not in keep]
    M = np.moveaxis(T, keep + rest, list(range(m))).reshape(d ** len(keep), -1)
    return M @ M.conj().T
worst = {k: 9.0 for k in ['fact', 'gA', 'cR', 'cj', 'eps', 'Xpos', 'sqrtCS', 'final', 'line3']}
for trial in range(60):
    d = [2, 3][trial % 2]; m = 2 if trial < 30 else (3 if d == 2 else 2)
    if trial >= 50 and d == 2: m = 4
    n = m + 1; t = rng.uniform(0, 0.75)
    kind = trial % 3
    phi = unit(rc(d ** m)); chi = unit(rc(d ** m))
    if kind == 1:   # low-rank / near max entangled spectators
        phi = unit(sum(np.kron(onb2(d)[0], unit(rc(d ** (m - 1)))) for _ in range(1)) + 0.3 * rc(d ** m))
    a = onb2(d); b = onb2(d)
    U = [np.kron(a[k], phi) for k in range(2)]; V = [np.kron(b[k], chi) for k in range(2)]
    if n <= 4:
        g = sectors_np(U, V, n, d)
        Oc = ops(m, d); w = np.kron(phi, chi)
        cR = {R: float(np.real(w.conj() @ Oc['L'][R] @ w)) for R in subsets(m)}
        Pa = Pmats_np([a[0], a[1]], [b[0], b[1]], 1, d); gA = gval(Pa[(0,)])
        # (1) factorisation g_S = c(S\A) * (A in S ? g_A : 2)
        for S in g:
            R = tuple(j - 1 for j in S if j != 0)
            pred = cR[R] * (gA if 0 in S else 2.0)
            worst['fact'] = min(worst['fact'], -abs(g[S] - pred))
        e = sum(t ** len(R) * cR[R] for R in cR if R)
        lhs = sum(t ** (len(S) - 1) * g[S] for S in g)
        worst['fact'] = min(worst['fact'], -abs(lhs - (2 * e / t + gA * (1 + e))))
        worst['gA'] = min(worst['gA'], gA + 2)
        worst['cR'] = min(worst['cR'], min(cR.values()))
        BK, DD = budgets_np(U, V, n, d)
        site = sum(BK[(j,)] for j in range(n))
        Pj = [np.trace(np.linalg.matrix_power(ptrace_keep(phi, m, d, [j]), 2)).real for j in range(m)]
        Pjc = [np.trace(np.linalg.matrix_power(ptrace_keep(chi, m, d, [j]), 2)).real for j in range(m)]
        q = [np.sqrt(Pj[j] * Pjc[j]) for j in range(m)]
        cj = [cR[(j,)] for j in range(m)]
        worst['cj'] = min(worst['cj'], min(cj[j] - (1 - q[j]) for j in range(m)))
        sig = lambda x: float(np.real(np.kron(x, x).conj() @ Oc['Pi'][()] @ np.kron(x, x)))
        sp, sc = sig(phi), sig(chi)
        worst['eps'] = min(worst['eps'], (sp - (1 - 0.25 * sum(1 - p for p in Pj))), (sc - (1 - 0.25 * sum(1 - p for p in Pjc))))
        X = 1 - 0.25 * sum(1 - p for p in Pj); Y = 1 - 0.25 * sum(1 - p for p in Pjc)
        worst['Xpos'] = min(worst['Xpos'], X, Y)
        worst['sqrtCS'] = min(worst['sqrtCS'], np.sqrt(sp * sc) - (1 - 0.25 * sum(1 - x for x in q)))
        worst['final'] = min(worst['final'], lhs + 2 * site)
        if abs(site - np.sqrt(sp * sc)) > 1e-9: print('budget mismatch', site, np.sqrt(sp * sc))
        if n == 3:
            c3 = 4 * t - 3
            worst['line3'] = min(worst['line3'], lhs + 2 * (site + c3 * BK[(0, 1, 2)]))
print({k: f'{v:+.2e}' for k, v in worst.items()})
print('expected: fact ~ 0 (identity), all others >= 0')
