"""Exact (rational) verification of the phase-independent diagonal certificates at n=2.
For every choice of points p_S in I_S (all 256), solve the LP, rationalise the representation vectors c_S,
and verify EXACTLY: (i) Pi(c_S - delta_{p_S}) = 0, (ii) sum_S 2^{|S|+1}|c_S(k)| <= 3^{z(k)} for all k."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
n = 2
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
pts = list(itertools.product(range(4), repeat=n)); N = len(pts); pid = {p:k for k,p in enumerate(pts)}
w = [3**sum(1 for a in p if a==0) for p in pts]
R1 = [[Fr(1,2) - (1 if a==b else 0) for b in range(4)] for a in range(4)]
Rn = [[R1[p[0]][q[0]]*R1[p[1]][q[1]] for q in pts] for p in pts]
eta = (-1)**(n-1)
Pi = [[(Fr(1 if i==j else 0) + eta*Rn[i][j])/2 for j in range(N)] for i in range(N)]
Pif = np.array([[float(x) for x in row] for row in Pi])
ev, evec = np.linalg.eigh(Pif); K = evec[:, ev < 0.5]; kd = K.shape[1]
IS = {S: [p for p in pts if all(p[j]==0 for j in S)] for S in subs}
def lp(choice):
    nS = len(subs); nv = nS*(kd+N) + 1; A = []; b = []
    for si, S in enumerate(subs):
        p = pid[choice[si]]; off = si*(kd+N)
        for k in range(N):
            for sg in (1, -1):
                row = np.zeros(nv); row[off:off+kd] = sg*K[k]; row[off+kd+k] = -1; A.append(row); b.append(-sg*(1.0 if k==p else 0.0))
    for k in range(N):
        row = np.zeros(nv)
        for si, S in enumerate(subs): row[si*(kd+N)+kd+k] = 2*2**len(S)
        row[-1] = -w[k]; A.append(row); b.append(0)
    c = np.zeros(nv); c[-1] = 1
    bounds = []
    for S in subs: bounds += [(None,None)]*kd + [(0,None)]*N
    r = linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds+[(0,None)], method='highs-ds')
    return [np.eye(N)[pid[choice[si]]] + K @ r.x[si*(kd+N):si*(kd+N)+kd] for si in range(nS)]
def matvec(M, v): return [sum(M[i][j]*v[j] for j in range(N)) for i in range(N)]
ok = 0; bad = []
for choice in itertools.product(*[IS[S] for S in subs]):
    cs = lp(choice); exact = []
    for si, S in enumerate(subs):
        c = [Fr(x).limit_denominator(240) for x in cs[si]]
        d = [c[k] - (1 if k == pid[choice[si]] else 0) for k in range(N)]
        if any(x != 0 for x in matvec(Pi, d)):
            # exact projection: c <- c - Pi d  (Pi d = 0 afterwards since Pi idempotent)
            pd = matvec(Pi, d); c = [c[k] - pd[k] for k in range(N)]
        exact.append(c)
    load = [sum(2*2**len(S)*abs(exact[si][k]) for si, S in enumerate(subs)) for k in range(N)]
    if all(load[k] <= w[k] for k in range(N)) and all(all(x == 0 for x in matvec(Pi, [exact[si][k] - (1 if k == pid[choice[si]] else 0) for k in range(N)])) for si in range(len(subs))):
        ok += 1
    else:
        bad.append((choice, max(float(load[k]/w[k]) for k in range(N))))
print(f'n=2 diagonal: exact certificates verified for {ok}/256 point choices; failures: {bad[:5]}')
