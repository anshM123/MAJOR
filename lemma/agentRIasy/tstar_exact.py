"""Exact certificate that t*_N = 1/3 for the plain enumerator LP: an exactly feasible enumerator with A_N = 0 and
A_{N-1} > 0 (maximise A_{N-1} subject to A_N = 0). Then q_N(t) = (4/3^N) sum_{k>=1} x^k A_{N-k}, x = 1-3t, is < 0 for
all small x < 0, i.e. the LP is negative at every t in (1/3, 1/3 + eps_N)."""
from flint import fmpq
import lpasy as L
for N in range(14, 26):
    def ex(N):
        e = [fmpq(1) if i == N else fmpq(0) for i in range(N + 1)]
        return [(e, fmpq(0), 'eq', 'AN=0')]
    rows, _ = L.build(N, extra=ex)
    c = [fmpq(-1) if i == N - 1 else fmpq(0) for i in range(N + 1)]
    out = None
    for r in (8.0, 4.0, 2.0, 6.0, 3.0):
        res, s = L.solve_float(N, rows, c, r)
        if res.status == 0:
            ev = L.exact_vertex(N, rows, c, res.x * s, res=res)
            if ev is not None and ev[3]:
                out = ev; break
    A = out[1]
    print(f'N={N}: exact feasible point with A_N = {A[N]}, A_(N-1)/(3^N/2) = {float(A[N-1] / fmpq(3 ** N, 2)):.4f}  (primal exact: {out[3]})')
