"""Extract the LP certificate (sharp 2/5 margin from block-partition s=1/2 endpoints + trace CS), n=3,4,5,
summarised by type: (number of traced sites |R|, block sizes, number of identity sites)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np, itertools
from lift_lp import subsets, target, linprog
def build(n):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}; out = []; lab = []
    full = frozenset(range(n))
    for R in subsets(range(n)):
        rest = sorted(full - R)
        out.append(np.eye(len(JJ))[idx[R]]); lab.append(('h>=0', len(R)))
        for J in subsets(rest):
            if J:
                v = np.zeros(len(JJ)); v[idx[R]] += 2; v[idx[J | R]] -= 1; out.append(v); lab.append(('CS', len(R), len(J), len(rest)-len(J)))
        for labv in itertools.product(range(n+1), repeat=len(rest)):
            blocks = {}
            for s, l in zip(rest, labv):
                if l: blocks.setdefault(l, set()).add(s)
            bl = list(blocks.values())
            if len(bl) < 2 or sorted(blocks) != list(range(1, len(bl)+1)): continue
            if [min(blocks[i]) for i in sorted(blocks)] != sorted(min(b) for b in bl): continue
            v = np.zeros(len(JJ))
            for k in range(len(bl)+1):
                for c in itertools.combinations(range(len(bl)), k):
                    v[idx[R.union(*[frozenset(bl[i]) for i in c])]] += (-0.5)**k
            out.append(v); lab.append(('EP', len(R), tuple(sorted(len(b) for b in bl)), len(rest)-sum(len(b) for b in bl)))
    return JJ, np.array(out), lab
for n in (2, 3, 4, 5):
    JJ, A, lab = build(n)
    t = target(n, .4, True)
    res = linprog(np.ones(len(A)), A_eq=A.T, b_eq=t, bounds=(0, None), method='highs')
    print(f"n={n}: sharp target feasible: {res.status==0}")
    if res.status == 0:
        agg = {}
        for a, l in zip(res.x, lab):
            if a > 1e-9: agg[l] = agg.get(l, 0) + a
        for l, a in sorted(agg.items(), key=lambda z: -z[1]): print(f"    {l}: total weight {a:.6f}")
