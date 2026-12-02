"""Is there theta_k in [0,1] (k odd) s.t. with Down/Up neighbour inequalities the transport closes?
capacity at even k': theta_{k'+1} N_{k'+1} chat(k'+1) + (1-theta_{k'-1}) N_{k'-1} chat(k'-1) <= N_{k'} c(k')."""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
import numpy as np
from math import comb
from scipy.optimize import linprog
from shd import c_T1, c_T2
def run(n, which, t=2/3, down_only=False):
    c = [c_T1(k, t) if which == 'T1' else c_T2(k, t) for k in range(n + 1)]
    odd = [k for k in range(3, n + 1, 2)]          # k=1 has c=0: nothing to send
    if not odd: return 1.0
    N = [comb(n, k) for k in range(n + 1)]
    ch = {k: -c[k] for k in odd}
    nv = len(odd) + 1          # thetas + margin eps (relative)
    A, b = [], []
    for kp in range(0, n + 1, 2):
        row = np.zeros(nv); rhs = N[kp] * c[kp]
        if kp + 1 in odd: row[odd.index(kp + 1)] += N[kp + 1] * ch[kp + 1]
        if kp - 1 in odd:
            row[odd.index(kp - 1)] -= N[kp - 1] * ch[kp - 1]; rhs -= N[kp - 1] * ch[kp - 1]
        row[-1] = N[kp] * c[kp] if kp > 0 else 0   # require slack eps * capacity
        A.append(row); b.append(rhs)
    obj = np.zeros(nv); obj[-1] = -1
    bounds = [(1, 1) if down_only else (0, 1)] * len(odd) + [(None, 1)]
    # up move impossible from k = n
    for i, k in enumerate(odd):
        if k == n: bounds[i] = (1, 1)
    r = linprog(obj, A_ub=np.array(A), b_ub=b, bounds=bounds)
    return -r.fun if r.status == 0 else None
for which in ['T1', 'T2']:
    print(which, 'down+up', [None if run(n, which) is None else round(run(n, which), 3) for n in range(3, 30)])
    print(which, 'down   ', [None if run(n, which, down_only=True) is None else round(run(n, which, down_only=True), 3) for n in range(3, 16)])
