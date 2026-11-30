"""Below the endpoint: the enumerator LP at Werner parameter t, objective q_N(t) = (4/3^N) sum_j (1-3t)^{N-j} A_j.
(a) minA_N: least A_N over the LP (A_N = 4^{-1} sum_{full weight} |Tr Pi E|^2; q_N(1/3) = 4 A_N / 3^N).
(b) t*_N = sup{t : LP_N(t) >= 0}, by bisection (floating point; the exact vertex at the end is re-verified).
Valid extra input (NOTES.md l. 1163, audit bound): q_N(1/3, C) >= 3^{-N} ||C||^2, i.e. A_N >= 1/2.
usage: python lp_t.py N0 N1 [--AN]   (--AN adds the constraint A_N >= 1/2)"""
import sys
from math import comb
from flint import fmpq
import lpasy as L


def obj(N, t):
    return [fmpq(4, 3 ** N) * (1 - 3 * t) ** (N - j) for j in range(N + 1)]


def extra_AN(N):
    e = [fmpq(1) if i == N else fmpq(0) for i in range(N + 1)]
    return [(e, fmpq(1, 2), 'ge', 'AN>=1/2')]


def lpval(N, t, extra=None):
    rows, _ = L.build(N, extra=extra)
    c = obj(N, t)
    for r in (8.0, 4.0, 2.0, 6.0, 3.0):
        res, s = L.solve_float(N, rows, c, r)
        if res.status != 0:
            continue
        ev = L.exact_vertex(N, rows, c, res.x * s, res=res)
        if ev is not None and ev[3] and ev[4]:
            return ev[0], ev[1]
    return None, None


if __name__ == '__main__':
    N0, N1 = int(sys.argv[1]), int(sys.argv[2])
    extra = extra_AN if '--AN' in sys.argv else None
    for N in range(N0, N1 + 1):
        # (a) min A_N : objective e_N
        rows, _ = L.build(N, extra=extra)
        cN = [fmpq(1) if i == N else fmpq(0) for i in range(N + 1)]
        mA = None
        for r in (8.0, 4.0, 2.0, 6.0, 3.0):
            res, s = L.solve_float(N, rows, cN, r)
            if res.status == 0:
                ev = L.exact_vertex(N, rows, cN, res.x * s, res=res)
                if ev is not None and ev[3] and ev[4]:
                    mA = ev[0]; break
        # (b) bisection on t in [1/3, 1/2] with rational t
        lo, hi = fmpq(1, 3), fmpq(1, 2)
        v, _ = lpval(N, hi, extra)
        if v is not None and v >= 0:
            ts = hi
        else:
            for _ in range(40):
                mid = (lo + hi) / 2
                v, _ = lpval(N, mid, extra)
                if v is None:
                    break
                if v >= 0:
                    lo = mid
                else:
                    hi = mid
            ts = lo
        print(f'N={N:2d}  min A_N = {mA} ({float(mA) if mA is not None else None})   t*_N ~ {float(ts):.10f}   '
              f't*-1/3 = {float(ts - fmpq(1, 3)):.3e}', flush=True)
