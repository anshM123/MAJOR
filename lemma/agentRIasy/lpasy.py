"""Enumerator LP for real/complex strongly balanced rank-two projectors on N qutrits (Prop 19 of
support-and-projector-notes/NOTES.md; qudit LP of Huber-Eltschka-Siewert-Guehne arXiv:1708.06298 Thm 4 with K = 2).

Conventions (NOTES.md Sec. 7):  A_j = 1/4 sum_{wt E=j} |Tr Pi E|^2,  B_j = 1/2 sum_{wt E=j} Tr(Pi E Pi E^*),
  A_0 = B_0 = 1, sum A = 3^N/2, B(x,y) = (2/3^N) A(x+8y, x-y), B_j >= A_j >= 0,
  shadow: coefficients of A(4x+2y, x-y) >= 0 (= Rains shadow, Tr[(Pi x Pi) (x) (2P_-)_T (2P_+)_{T^c}] >= 0),
  balance: A_1 = B_1 = 0 (+ optional t-uniformity A_j = B_j = 0, j <= t).
Objective q_N = (4/3^N) sum_j (-1/2)^{N-j} A_j = 2 (5/6)^N sum_j (-1/5)^j B_j.

Floating LP (HiGHS) on rescaled variables a_j = A_j / s_j, s_j = C(N,j) 8^j / (2 3^N) (a_j = 1 for the Haar average);
the optimal vertex is then recomputed exactly (python-flint fmpq) from the active set, and primal feasibility and
dual feasibility (complementary slackness) are checked in exact arithmetic.

usage: python lpasy.py N0 N1 [--noshadow] [--noBA] [--unif t]
"""
import sys
from math import comb
import numpy as np
from scipy.optimize import linprog
from flint import fmpq, fmpq_mat


def kraw(N, p, q, r, s):
    """integer matrix M with (M A)_m = coeff of x^{N-m} y^m in sum_j A_j (p x + q y)^{N-j} (r x + s y)^j."""
    M = [[0] * (N + 1) for _ in range(N + 1)]
    for j in range(N + 1):
        for h in range(N - j + 1):
            c1 = comb(N - j, h) * p ** (N - j - h) * q ** h
            for g in range(j + 1):
                M[h + g][j] += c1 * comb(j, g) * r ** (j - g) * s ** g
    return M


def build(N, shadow=True, BA=True, unif=1, extra=None):
    """exact constraint data: list of (row(list of fmpq), rhs, kind) kind in {'eq','ge'}; objective c."""
    K = kraw(N, 1, 8, 1, -1)          # 3^N B_m / 2 = sum_j K[m][j] A_j
    Ks = kraw(N, 4, 2, 1, -1)
    nv = N + 1
    rows = []
    e = lambda j: [fmpq(1) if i == j else fmpq(0) for i in range(nv)]
    Brow = lambda m: [fmpq(2 * K[m][i], 3 ** N) for i in range(nv)]
    rows.append((e(0), fmpq(1), 'eq', 'A0=1'))
    rows.append(([fmpq(1)] * nv, fmpq(3 ** N, 2), 'eq', 'sumA'))
    for j in range(1, unif + 1):
        rows.append((e(j), fmpq(0), 'eq', f'A{j}=0'))
        rows.append((Brow(j), fmpq(0), 'eq', f'B{j}=0'))
    if BA:
        for m in range(unif + 1, N + 1):
            rows.append(([Brow(m)[i] - e(m)[i] for i in range(nv)], fmpq(0), 'ge', f'B{m}-A{m}'))
    if shadow:
        for m in range(N + 1):
            rows.append(([fmpq(Ks[m][i]) for i in range(nv)], fmpq(0), 'ge', f'S{m}'))
    for j in range(nv):
        rows.append((e(j), fmpq(0), 'ge', f'A{j}>=0'))
    if extra:
        rows += extra(N)
    c = [fmpq(4 * (-1) ** (N - j), 3 ** N * 2 ** (N - j)) for j in range(nv)]
    return rows, c


def solve_float(N, rows, c, r=8.0):
    """HiGHS on rescaled variables a_j = A_j/s_j, s_j proportional to C(N,j) r^j (sum s = 3^N/2)."""
    nv = N + 1
    s = np.array([comb(N, j) * r ** j for j in range(nv)], dtype=float)
    s = s / s.sum() * 3.0 ** N / 2
    Aeq, beq, Aub, bub = [], [], [], []
    ubmap = []
    for k, (rw, b, kind, name) in enumerate(rows):
        rr = np.array([float(x) for x in rw]) * s
        sc = np.max(np.abs(rr))
        if sc == 0:
            continue
        if kind == 'eq':
            Aeq.append(rr / sc); beq.append(float(b) / sc)
        else:
            Aub.append(-rr / sc); bub.append(-float(b) / sc); ubmap.append(k)
    cc = np.array([float(x) for x in c]) * s
    cc = cc / np.max(np.abs(cc))
    res = linprog(cc, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq), b_eq=beq, bounds=[(None, None)] * nv,
                  method='highs')
    res.ubmap = ubmap
    return res, s


def exact_vertex(N, rows, c, xf, tol=1e-7, res=None):
    """Recompute the vertex from the constraints active at the float solution xf (true A_j); verify exactly.
    Returns (value, A(list fmpq), active names, dual-check ok)."""
    nv = N + 1
    def val(r):
        return sum(float(r[i]) * xf[i] for i in range(nv))
    act = [k for k, row in enumerate(rows) if row[2] == 'eq']
    slack = res.ineqlin.residual; dual = -res.ineqlin.marginals
    order = sorted(range(len(slack)), key=lambda i: (slack[i], -dual[i]))
    act += [res.ubmap[i] for i in order if slack[i] < 1e-6 or dual[i] > 1e-9]
    # choose a maximal independent subset of active rows (exact rank via fmpq_mat rref)
    chosen = []
    M = None
    for k in act:
        cand = chosen + [k]
        Mt = fmpq_mat([rows[i][0] for i in cand])
        if Mt.rank() == len(cand):
            chosen = cand
        if len(chosen) == nv:
            break
    if len(chosen) < nv:
        return None
    Mm = fmpq_mat([rows[i][0] for i in chosen])
    bb = fmpq_mat([[rows[i][1]] for i in chosen])
    x = Mm.solve(bb)
    A = [x[i, 0] for i in range(nv)]
    # exact primal feasibility
    ok = True
    for (r, b, kind, name) in rows:
        v = sum(r[i] * A[i] for i in range(nv))
        if kind == 'eq' and v != b:
            ok = False
        if kind == 'ge' and v < b:
            ok = False
    # exact dual: c = sum_k y_k row_k over chosen; y >= 0 on 'ge' rows
    y = Mm.transpose().solve(fmpq_mat([[ci] for ci in c]))
    dual_ok = all(y[i, 0] >= 0 for i, k in enumerate(chosen) if rows[k][2] == 'ge')
    value = sum(c[i] * A[i] for i in range(nv))
    names = [rows[k][3] for k in chosen if rows[k][2] == 'ge']
    duals = {rows[k][3]: y[i, 0] for i, k in enumerate(chosen)}
    return value, A, names, ok, dual_ok, duals


def Bvec(N, A):
    K = kraw(N, 1, 8, 1, -1)
    return [sum(fmpq(2 * K[m][j], 3 ** N) * A[j] for j in range(N + 1)) for m in range(N + 1)]


def run(N, shadow=True, BA=True, unif=1, extra=None, verbose=True):
    rows, c = build(N, shadow, BA, unif, extra)
    for r in (8.0, 4.0, 2.0, 6.0, 3.0):
        res, s = solve_float(N, rows, c, r)
        if res.status != 0:
            continue
        ev = exact_vertex(N, rows, c, res.x * s, res=res)
        if ev is not None and ev[3] and ev[4]:
            return float(ev[0]), ev
    return None


if __name__ == '__main__':
    N0, N1 = int(sys.argv[1]), int(sys.argv[2])
    shadow = '--noshadow' not in sys.argv
    BA = '--noBA' not in sys.argv
    unif = int(sys.argv[sys.argv.index('--unif') + 1]) if '--unif' in sys.argv else 1
    for N in range(N0, N1 + 1):
        out = run(N, shadow, BA, unif)
        if out is None:
            print(N, 'infeasible/failed'); continue
        f, ev = out
        if ev is None:
            print(f'N={N} float {f:+.6f}  (exact vertex not recovered)'); continue
        value, A, names, ok, dok, duals = ev
        B = Bvec(N, A)
        F = sum(fmpq((-1) ** j, 5 ** j) * B[j] for j in range(N + 1))
        print(f'N={N:2d} q_LP={float(value):+.6f} exact={value if N <= 13 else "..."} primal_ok={ok} dual_ok={dok} '
              f'F=sum(-1/5)^jB_j={float(F):+.4f}', flush=True)
        print('   active ineqs:', ' '.join(names))
        print('   A/s :', ' '.join(f'{float(A[j]) / (comb(N, j) * 8 ** j / (2 * 3 ** N)):.3g}' for j in range(N + 1)))
        print('   B   :', ' '.join(f'{float(B[j]):.4g}' for j in range(N + 1)))
