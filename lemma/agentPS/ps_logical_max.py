"""Is the twirled logical constraint g(t1)+g(t2)+g(t3) <= 3 implied by LP+shadow?  Maximise each partition sum over the
LP+shadow polytope (HiGHS, then exact vertex via lpasy.exact_vertex).  usage: python ps_logical_max.py N0 N1"""
import sys
sys.path.insert(0, '../agentRIasy')
from flint import fmpq
import lpasy as L, ps_logical as P
for N in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    rows, _ = L.build(N)
    G = {t: P.g_row(N, t) for t in range(N + 1)}
    best = None
    for tr in P.triples(N):
        if tr[0] == N: continue
        c = [-(G[tr[0]][j] + G[tr[1]][j] + G[tr[2]][j]) for j in range(N + 1)]
        v = None
        for r in (8.0, 4.0, 2.0):
            res, s = L.solve_float(N, rows, c, r)
            if res.status != 0: continue
            ev = L.exact_vertex(N, rows, c, res.x * s, res=res)
            if ev is not None and ev[3] and ev[4]:
                v = -ev[0]; break
        if v is not None and (best is None or v > best[0]):
            best = (v, tr)
    print(f'N={N}: max over LP+shadow of g(t1)+g(t2)+g(t3), (t1<N) = {best[0]} = {float(best[0]):.6f} at {best[1]}  (bound 3)', flush=True)
