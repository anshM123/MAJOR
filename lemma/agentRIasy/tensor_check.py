"""Exact check of tensor stability of the enumerator LP (Prop RIA1 in RIasy.md).
For the exact extremal enumerator A^(N0) of the LP at N0 (from lpasy.run) and the GHZ vector g_r (r >= 2), the
product enumerator A^(N0) * A^(g_r) satisfies every LP constraint at N0 + r, and q_{N0+r} = q_{N0} * q_r(g_r).
GHZ_r enumerator (K = 1 normalisation, A_w = sum_{wt E = w} |<g|E|g>|^2):
  A_w = C(r,w) (2^w + 2(-1)^w)/3 for w < r (Z-type stabilisers with sum z = 0), A_r = that + 2*3^(r-1)."""
from math import comb
from flint import fmpq
import lpasy as L


def ghz_enum(r):
    A = [fmpq(comb(r, w) * (2 ** w + 2 * (-1) ** w), 3) for w in range(r + 1)]
    A[r] += 2 * 3 ** (r - 1)
    return A


def qK1(A, r, t=fmpq(1, 2)):
    return sum((1 - 3 * t) ** (r - w) * A[w] for w in range(r + 1)) / 3 ** r


def polymul(a, b):
    c = [fmpq(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


if __name__ == '__main__':
    for r in range(2, 8):
        g = ghz_enum(r)
        assert sum(g) == 3 ** r
        print(f'r={r}: q_r(g_r) = {qK1(g, r)} = {float(qK1(g, r)):.6f}')
    for N0 in (9, 10, 11):
        f, ev = L.run(N0)
        val, A, *_ = ev
        for r in range(2, 7):
            N = N0 + r
            P = polymul(A, ghz_enum(r))
            rows, c = L.build(N)
            ok = True
            for (rw, b, kind, name) in rows:
                v = sum(rw[i] * P[i] for i in range(N + 1))
                if (kind == 'eq' and v != b) or (kind == 'ge' and v < b):
                    ok = False; print('  violated', name)
            qv = sum(c[i] * P[i] for i in range(N + 1))
            print(f'N0={N0} r={r}: product feasible at N={N}: {ok};  q = {float(qv):+.6f} = q_N0*q_r(g) : '
                  f'{qv == val * qK1(ghz_enum(r), r)}')
