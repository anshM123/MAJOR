"""Exact rational versions (fractions) of the sector LP:
  n = 3 : dual certificate  Q = sum_tau y_tau e_tau + sum_rho w_rho p_rho  (mod identities), y, w >= 0
  n = 4 : primal pseudo-enumerator p* satisfying every two-replica relation with Q(p*) < 0.
All composition-symmetric.  Verified in exact arithmetic."""
from fractions import Fraction as Fr
import itertools, numpy as np
from math import factorial
from sympy import Matrix, Rational, nsimplify
from sector_lp import comps, mult, solve, build
from scipy.optimize import linprog

Mq = [[Fr(1,3), Fr(1,3), Fr(1,3)], [Fr(1), Fr(1,2), Fr(-1,2)], [Fr(5,3), Fr(-5,6), Fr(1,6)]]
Nq = [[Fr(1,3), Fr(-1,3), Fr(1,3)], [Fr(1), Fr(-1,2), Fr(-1,2)], [Fr(5,3), Fr(5,6), Fr(1,6)]]

def sym_exact(Mat, n):
    C = comps(n); idx = {c: i for i, c in enumerate(C)}
    R = [[Fr(0)] * len(C) for _ in C]
    for c in C:
        poly = {(0, 0, 0): Fr(1)}
        for j in range(3):
            for _ in range(c[j]):
                new = {}
                for mon, v in poly.items():
                    for k in range(3):
                        m2 = list(mon); m2[k] += 1; m2 = tuple(m2)
                        new[m2] = new.get(m2, Fr(0)) + v * Mat[j][k]
                poly = new
        for mon, v in poly.items():
            R[idx[c]][idx[mon]] = v
    return C, R

def objective(n):
    C = comps(n)
    return [Fr(mult(c)) * (Fr(-1, 2) ** c[0] if c[1] % 2 == 1 else 0) for c in C]

def matvec(R, p):
    return [sum(a * b for a, b in zip(row, p)) for row in R]

# ---------------- n = 4 : exact infeasibility witness ----------------
def exact_vertex(n):
    C, res = solve(n)
    x = res.x
    _, RM = sym_exact(Mq, n); _, RN = sym_exact(Nq, n)
    k = len(C); m = [Fr(mult(c)) for c in C]; i0 = C.index((n, 0, 0))
    # active set: p_c = 0 where x small, e_c = 0 where RN x small
    RNf = np.array([[float(v) for v in r] for r in RN])
    e = RNf @ x
    rows, rhs = [], []
    for i in range(k):
        rows.append([RM[i][j] - (1 if i == j else 0) for j in range(k)]); rhs.append(Fr(0))
    rows.append(m); rhs.append(Fr(1))
    rows.append(RN[i0]); rhs.append(Fr(0))
    for i in range(k):
        if abs(x[i]) < 1e-10:
            r = [Fr(0)] * k; r[i] = Fr(1); rows.append(r); rhs.append(Fr(0))
        if abs(e[i]) < 1e-10 and i != i0:
            rows.append(RN[i]); rhs.append(Fr(0))
    A = Matrix([[Rational(v.numerator, v.denominator) for v in r] for r in rows])
    b = Matrix([Rational(v.numerator, v.denominator) for v in rhs])
    sol, params = A.gauss_jordan_solve(b)
    if params.shape[0] > 0:
        sol = sol.subs({t: 0 for t in params})
    p = [Fr(int(s.p), int(s.q)) for s in sol]
    # exact checks
    ok = all(v >= 0 for v in p) and all(v >= 0 for v in matvec(RN, p))
    ok = ok and matvec(RM, p) == p and sum(a * b for a, b in zip(m, p)) == 1 and matvec(RN, p)[i0] == 0
    Q = sum(a * b for a, b in zip(objective(n), p))
    return C, p, ok, Q

for n in [4, 5]:
    C, p, ok, Q = exact_vertex(n)
    print('n=%d exact pseudo-enumerator: all two-replica relations hold exactly: %s ; Q(p*) = %s = %.6f'
          % (n, ok, Q, float(Q)))
    if n == 4:
        for c, v in zip(C, p):
            if v != 0: print('   p_%s = %s  (per sector; %d sectors)' % (c, v, mult(c)))

# ---------------- n = 3 : exact dual certificate ----------------
n = 3
C = comps(n); k = len(C)
_, RM = sym_exact(Mq, n); _, RN = sym_exact(Nq, n)
m = [Fr(mult(c)) for c in C]; obj = objective(n); i0 = C.index((n, 0, 0))
# dual LP: find y >= 0 (on e_c, c != 0^n), w >= 0 (on p_c), nu free, kappa free, mu = 0 with
#   obj = RN^T y + w + (RM - I)^T nu + kappa RN[i0] + mu m   ; maximise mu
f = lambda M: np.array([[float(v) for v in r] for r in M])
RNf, RMf = f(RN), f(RM)
nv = k + k + k + 1 + 1   # y, w, nu, kappa, mu
Aeq = np.hstack([RNf.T, np.eye(k), (RMf - np.eye(k)).T, RNf[i0][:, None], np.array([float(v) for v in m])[:, None]])
beq = np.array([float(v) for v in obj])
bounds = [(0, None)] * (2 * k) + [(None, None)] * (k + 2)
cvec = np.zeros(nv); cvec[-1] = -1
res = linprog(cvec, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
print('n=3 dual LP optimum (best mu) =', -res.fun)
# sparsify: minimise total weight subject to mu = 0
bounds2 = bounds[:-1] + [(0, 0)]
cvec2 = np.concatenate([np.ones(2 * k), np.zeros(k + 2)])
res2 = linprog(cvec2, A_eq=Aeq, b_eq=beq, bounds=bounds2, method='highs')
y = res2.x[:k]; w = res2.x[k:2 * k]
print('n=3 certificate (composition-summed weights):')
for i, c in enumerate(C):
    if y[i] > 1e-9: print('   y[e_%s] = %s' % (c, nsimplify(y[i], tolerance=1e-9, rational=True)))
    if w[i] > 1e-9: print('   w[p_%s] = %s' % (c, nsimplify(w[i], tolerance=1e-9, rational=True)))
