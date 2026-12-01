"""LP with BLOCK lifts of the dimension-free two-copy endpoint (BGH): for disjoint nonempty blocks A, B and every
trace/identity pattern R on the remaining sites:  h_R - (h_{A u R} + h_{B u R})/2 + h_{A u B u R}/4 >= 0.
Plus block CS (h_{J u R} <= 2 h_R), block monogamy, h >= 0.  Targets: FO_n, q_{n,2/5} >= 0, sharp."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from lift_lp import *
def build_block(n, use3=False):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}; rows = set()
    out = []
    def addrow(d):
        v = np.zeros(len(JJ))
        for J, c in d.items(): v[idx[J]] += c
        key = tuple(np.round(v, 9))
        if key not in rows: rows.add(key); out.append(v)
    full = frozenset(range(n))
    for R in subsets(range(n)):
        addrow({R: 1.0})
        rest = full - R
        for J in subsets(rest):
            if J: addrow({R: 2.0, J | R: -1.0})                  # CS on contraction
        # block endpoint: choose disjoint nonempty A,B inside rest; sites of rest not in A u B are 'identity'
        restl = sorted(rest)
        for lab in itertools.product(range(3), repeat=len(restl)):   # 0: identity, 1: A, 2: B
            A = frozenset(s for s, l in zip(restl, lab) if l == 1); B = frozenset(s for s, l in zip(restl, lab) if l == 2)
            if A and B and min(A) < min(B):
                addrow({R: 1.0, A | R: -0.5, B | R: -0.5, A | B | R: 0.25})
        if use3:
            for lab in itertools.product(range(4), repeat=len(restl)):
                bl = [frozenset(s for s, l in zip(restl, lab) if l == i) for i in (1, 2, 3)]
                if all(bl) and min(bl[0]) < min(bl[1]) < min(bl[2]):
                    d = {}
                    for k in range(4):
                        for c in itertools.combinations(range(3), k):
                            J = R.union(*[bl[i] for i in c]); d[J] = d.get(J, 0) + (-0.5)**k
                    addrow(d)
    return JJ, np.array(out)
def best(JJ, A, t):
    e0 = np.zeros(len(JJ)); e0[0] = 1
    res = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]), b_eq=t,
                  bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
    return -res.fun
for use3 in (False, True):
    for n in (3, 4, 5, 6):
        if use3 and n > 5: continue
        JJ, A = build_block(n, use3); idx = {J: i for i, J in enumerate(JJ)}
        fo = np.zeros(len(JJ)); fo[idx[frozenset()]] += n; fo[idx[frozenset(range(n))]] += 0.5
        for j in range(n): fo[idx[frozenset([j])]] -= 1
        print(f"use3={use3} n={n} (#ineq {len(A)}): FO_n slack >= {best(JJ, A, fo):+.5f};  q_(2/5)/||C||^2 >= {best(JJ, A, target(n, .4, False)):+.5f} (mu={0.6**n/3:.5f})", flush=True)
