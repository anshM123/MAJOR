"""Phase-independent certificates for the diagonal sub-family at given n.
For every choice of points p_S in I_S, find real vectors c_S with Pi(c_S) = Pi(delta_{p_S}) (Pi = projector on V_diag)
such that sum_S 2^{|S|+1} |c_S| <= w pointwise (w_k = 3^{z(k)}). Then by the triangle inequality
 2 sum_S 2^|S| |t_{p_S}| <= sum_k w_k |t_k| for all complex t in V_diag. Reports the worst LP value (needs <= 1)."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
n = int(sys.argv[1])
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
pts = list(itertools.product(range(4), repeat=n)); N = len(pts); pid = {p:k for k,p in enumerate(pts)}
w = np.array([3.0**sum(1 for a in p if a==0) for p in pts])
R1 = 0.5*np.ones((4,4)) - np.eye(4); Rn = np.array([[1.0]])
for _ in range(n): Rn = np.kron(Rn, R1)
eta = (-1)**(n-1); Pi = (np.eye(N) + eta*Rn)/2
# kernel basis K (Pi K = 0): c = delta_p + K y
ev, evec = np.linalg.eigh(Pi); K = evec[:, ev < 0.5]; kd = K.shape[1]
IS = {S: [p for p in pts if all(p[j]==0 for j in S)] for S in subs}
def solve(choice):
    # variables per sector: y_S (kd, free), u_S (N, >=0); minimise s with sum_S m_S u_S <= s*w
    nS = len(subs); nv = nS*(kd+N) + 1
    A_ub = []; b_ub = []
    for si, S in enumerate(subs):
        p = pid[choice[si]]; off = si*(kd+N)
        for k in range(N):
            # +-(delta_p + K y)_k <= u_k
            for sg in (1, -1):
                row = np.zeros(nv); row[off:off+kd] = sg*K[k]; row[off+kd+k] = -1
                A_ub.append(row); b_ub.append(-sg*(1.0 if k==p else 0.0))
    for k in range(N):
        row = np.zeros(nv)
        for si, S in enumerate(subs): row[si*(kd+N)+kd+k] = 2*2**len(S)
        row[-1] = -w[k]; A_ub.append(row); b_ub.append(0)
    c = np.zeros(nv); c[-1] = 1
    bounds = []
    for S in subs: bounds += [(None,None)]*kd + [(0,None)]*N
    bounds += [(0,None)]
    r = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method='highs')
    return r.fun
# symmetry: permutations of {1,2,3} per site and of sites; enumerate canonical choices
def canon(choice):
    best = None
    for perm in itertools.permutations(range(n)):
        ch = [tuple(p[perm[j]] for j in range(n)) for p in choice]
        # relabel nonzero symbols per site by first appearance
        out = []
        maps = [dict() for _ in range(n)]
        for p in ch:
            q = []
            for j, a in enumerate(p):
                if a == 0: q.append(0)
                else:
                    if a not in maps[j]: maps[j][a] = len(maps[j])+1
                    q.append(maps[j][a])
            out.append(tuple(q))
        # sectors must also be permuted consistently: reorder by permuted sector index
        key = tuple(out[subs.index(tuple(sorted(perm.index(j) for j in S)))] if False else o for o, S in zip(out, subs))
        if best is None or key < best: best = key
    return best
seen = set(); worst = 0; cnt = 0
mode = sys.argv[2] if len(sys.argv) > 2 else 'all'
def gen():
    if mode == 'all':
        yield from itertools.product(*[IS[S] for S in subs])
    else:
        rng = np.random.default_rng(int(sys.argv[3]))
        # structured: every sector's point = the 'most-zero' point, then random
        yield tuple(tuple(0 for _ in range(n)) if True else None for S in subs)
        for _ in range(int(sys.argv[4])):
            yield tuple(IS[S][rng.integers(len(IS[S]))] for S in subs)
        # biased: points with many zeros
        for _ in range(int(sys.argv[4])):
            ch = []
            for S in subs:
                c = [p for p in IS[S] if rng.random() < 0.6**sum(1 for a in p if a != 0)] or [IS[S][0]]
                ch.append(c[rng.integers(len(c))])
            yield tuple(ch)
for choice in gen():
    cnt += 1
    key = tuple(choice) if n > 2 else None
    # cheap symmetry: relabel nonzero symbols per site (S_3 per site)
    maps = [dict() for _ in range(n)]; out = []
    for p in choice:
        q = []
        for j, a in enumerate(p):
            if a == 0: q.append(0)
            else:
                if a not in maps[j]: maps[j][a] = len(maps[j])+1
                q.append(maps[j][a])
        out.append(tuple(q))
    key = tuple(out)
    if key in seen: continue
    seen.add(key)
    v = solve(choice); worst = max(worst, v)
    if mode != 'all' and v > 1 - 1e-7: print('  value', round(v,9), 'config', choice, flush=True)
print(f'n={n}: {cnt} point choices, {len(seen)} classes; worst LP value = {worst:.10f} (<= 1 proves the diagonal case)')
